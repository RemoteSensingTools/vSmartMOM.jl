#!/usr/bin/env julia

include("ACOSRound1LUTRelease.jl")
const LUTOBS = ACOSRound1LUTRelease

function selection(args)
    indices = parse.(Int, args)
    !isempty(indices) && all(i -> 1 <= i <= 80, indices) && allunique(indices) ||
        error("provide a nonempty, disjoint list of scene indices (1--80)")
    return indices
end

function plan_lut_run(args)
    length(args) >= 2 || error("usage: plan RELEASE SCENE ...")
    release = LUTOBS.open_release(args[1])
    LUTOBS.read_audit(release)
    ids = selection(args[2:end])
    rows = map(ids) do i
        scene = "acos19_" * lpad(i, 3, '0')
        case = LUTOBS.stored_scene(release, scene)
        (; scene, eligible=count(case.ready))
    end
    @info "Validated observation plan (no retrievals run)" arm=release.m.arm scenes=length(ids) eligible=sum(r.eligible for r in rows)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__) && !isempty(ARGS) && ARGS[1] == "plan"
    plan_lut_run(ARGS[2:end])
    exit()
end

include("run_acos_round1_retrievals.jl")
const RUN_MEMBERS = [11; collect(1:10)]
const FIT_SOURCE = bytes2hex(sha256(vcat(
    read(@__FILE__), read(joinpath(@__DIR__, "OptimalEstimation.jl")))))

function lut_fit_identity(setup, sc, release, case, member)
    inputs = provenance(setup, sc)
    require_provenance(case.identity, inputs)
    y = Vector{Float64}(view(case.y, :, member))
    from_uncorrected = get(case.entries[member], :fit_sha256, "")
    return (; inputs..., imperfect_driver_signature=FIT_SOURCE,
            corrected_radiance_sha256=bytes2hex(sha256(reinterpret(UInt8, y))),
            albedo_source_fit_sha256=from_uncorrected, lut_sha256=release.m.lut_sha256)
end

function lut_fit_arm(setup, release, index, members)
    sc = R.scene_inputs(setup, index)
    scene = sc.reference.scene_id
    case = LUTOBS.stored_scene(release, scene)
    case.var == sc.data.var || error("new release changed the measurement variances")
    weights = R.decoded_profile(R.PROFILE[], sc.reference.xco2_ppm).weights
    initial = Ref{Union{Nothing,ForwardEvaluation}}(nothing)

    # Match the signed baseline's analytical Jacobian and exact elastic forward evaluation.
    function evaluate_trial(x)
        trial = R.trial_from_state(setup, sc.reference, x)
        analytic = R.with_jacobian(setup, trial)
        exact = forward(setup, trial)
        norm((analytic.measurement .- exact) ./ sqrt.(sc.data.var)) / sqrt(length(exact)) < 0.005 ||
            error("analytic and generating forward calculations disagree at a trial state")
        return ForwardEvaluation(exact, analytic.jacobian, analytic.band_ranges)
    end
    function evaluate(x)
        if x == sc.xa
            initial[] === nothing && (initial[] = evaluate_trial(x))
            return initial[]
        end
        return evaluate_trial(x)
    end
    for member in members
        arm = release.m.arm
        if !case.ready[member]
            @info "No LUT-corrected fit for unavailable member" scene member arm status=case.entries[member].status
            continue
        end
        case.y[:,member] == sc.data.uncorr[:,member] - case.d[:,member] ||
            error("corrected radiance does not come from this member's original observation")
        identity = lut_fit_identity(setup, sc, release, case, member)
        path = joinpath(ROOT_OUT, arm, scene * "_member" * lpad(member, 2, '0') * ".nc")
        if isfile(path)
            NCDataset(path, "r") do ds
                require_provenance(ds.attrib, (; identity..., scene_id=scene, arm, member, retrieval_attempt_complete=1))
            end
            continue
        end
        history = IterationRecord[]
        result, failure = nothing, ""
        @info "Starting LUT-corrected fit" scene member arm
        try
            result = solve_optimal_estimation(evaluate, case.y[:,member], sc.data.var, sc.xa, sc.Sa;
                record_callback=rec -> push!(history, rec))
        catch err
            err isa InterruptException && rethrow()
            failure = sprint(showerror, err)
            @error "Fit failed" scene member arm exception=(err,catch_backtrace())
        end
        write_fit(path, sc, identity, arm, member, result, history, weights, failure)
        @info "Published LUT-corrected fit attempt" path converged=(result !== nothing && result.converged)
        result === nothing && error("failed fit recorded; investigate before continuing")
    end
end

function inspect_lut_pilot(setup, release, index)
    sc = R.scene_inputs(setup, index)
    case = LUTOBS.stored_scene(release, sc.reference.scene_id)
    member = 11
    identity = lut_fit_identity(setup, sc, release, case, member)
    path = joinpath(ROOT_OUT, release.m.arm, sc.reference.scene_id * "_member11.nc")
    return NCDataset(path, "r") do ds
        require_provenance(ds.attrib, (; identity..., scene_id=sc.reference.scene_id,
                                        arm=release.m.arm, member, retrieval_attempt_complete=1))
        good = isempty(ds.attrib["failure"]) && ds.attrib["converged"] == 1 &&
               ds.attrib["fit_quality_ok"] == 1
        if !good
            return (; passed=false, path)
        end
        x = Float64.(ds["state"][:])
        k = Float64.(ds["measurement_jacobian"][:,:])
        finite = all(isfinite, x) && all(isfinite, k) && all(isfinite, ds["model_radiance"][:]) &&
                 all(isfinite, ds["posterior_covariance"][:,:]) && all(isfinite, ds["averaging_kernel"][:,:])
        positive_finite(v) = all(z -> isfinite(z) && z > 0, v)
        anchors = R.RRSXCO2Common.surface_basis_grids(R.FT)
        physical = finite && x[1] > 0 && positive_finite(x[R.CO2]) &&
            positive_finite(exp.(x[R.AOD])) && positive_finite(exp.(x[R.Z0])) &&
            all(1:3) do i
                rho = R.band_surface(Tuple(x[R.surface_cols(i)]), anchors[i], setup.grids[i]).albedo
                all(v -> 0 <= v <= 1, rho)
            end
        return (; passed=physical, path, sha256=LUTOBS.digest(path), xco2_ppm=ds.attrib["xco2_ppm"])
    end
end

function verify_forward_source(release)
    repo = realpath(joinpath(@__DIR__, "..", ".."))
    realpath(pkgdir(R.vSmartMOM)) == repo || error("Julia is using a different vSmartMOM checkout")
    run(`git -C $repo diff --quiet $(release.source_commit) -- src ext Project.toml RRS_XCO2/config RRS_XCO2/scripts RRS_XCO2/inversion/OptimalEstimation.jl RRS_XCO2/inversion/instrument/SyntheticOCO2.jl`)
end

function lut_main(args)
    length(args) >= 2 || error("usage: plan RELEASE SCENE ... | pilot RELEASE | fit RELEASE SCENE ...")
    mode = args[1]
    mode == "pilot" || mode == "fit" || error("unknown mode $mode")
    release = LUTOBS.open_release(args[2])
    LUTOBS.read_audit(release)
    ids = mode == "pilot" ? collect(PILOTS) : selection(args[3:end])
    release.root == realpath(R.ROUND1_OUT) || error("ROUND1_OUT must select the release's original input directory")
    realpath(ROOT_OUT) == realpath(joinpath(release.root, "retrievals_round1")) ||
        error("keep the original Round 1 output root; the new arm has its own subdirectory")
    report = joinpath(CHECK_DIR, release.m.arm * "_pilot_" * release.manifest_sha256 * ".json")
    gate_identity = (; arm=release.m.arm, release.manifest_sha256, imperfect_driver_signature=FIT_SOURCE)
    if mode == "fit"
        isfile(report) || error("run the two noiseless pilot fits for this validated release first")
        require_provenance(JSON3.read(read(report)), (; gate_identity..., passed=true))
    end
    verify_forward_source(release)
    setup = R.initialize_elastic()
    require_checks(setup)
    if mode == "pilot"
        length(args) == 2 || error("pilot scenes and noiseless member are fixed")
        for idx in PILOTS
            sc = R.scene_inputs(setup, idx)
            case = LUTOBS.stored_scene(release, sc.reference.scene_id)
            case.ready[11] || error("pilot member unavailable in scene $(sc.reference.scene_id)")
        end
        for idx in PILOTS
            lut_fit_arm(setup, release, idx, [11])
        end
    end
    checks = [inspect_lut_pilot(setup, release, idx) for idx in PILOTS]
    passed = all(r -> r.passed, checks)
    if mode == "pilot" && !isfile(report)
        atomic_json(report, (; gate_identity..., passed, checks))
    end
    passed || error("at least one clear/aerosol noiseless pilot did not pass; no batch enabled")
    saved = JSON3.read(read(report))
    require_provenance(saved, (; gate_identity..., passed=true))
    [r.sha256 for r in saved.checks] == [r.sha256 for r in checks] || error("pilot products changed")
    if mode == "fit"
        @info "Starting assigned LUT-corrected fits" arm=release.m.arm scenes=ids
        for idx in ids
            lut_fit_arm(setup, release, idx, RUN_MEMBERS)
        end
    else
        @info "Both noiseless LUT-corrected pilots passed" report
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && lut_main(ARGS)
