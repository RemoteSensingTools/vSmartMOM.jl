#!/usr/bin/env julia

include("ACOSGridRound1Retrieval.jl")
const R = ACOSGridRound1Retrieval
using .ACOSGridRound1Retrieval.OptimalEstimation
using Dates, JSON3, LinearAlgebra, NCDatasets, SHA

const ROOT_OUT = get(ENV, "ROUND1_RETRIEVAL_OUT", joinpath(R.ROUND1_OUT, "retrievals_round1"))
const CHECK_DIR = joinpath(ROOT_OUT, "validation")
const PILOTS = (1, 18)
const SIGNATURE = bytes2hex(sha256(vcat(
    read(joinpath(@__DIR__, "ACOSGridRound1Retrieval.jl")),
    read(joinpath(@__DIR__, "ACOSGridRound1Elastic.jl")),
    read(@__FILE__))))

forward(setup, trial; bands=1:3) =
    reduce(vcat, [b.measurement for b in R.evaluate_elastic(setup, trial; bands)])

function difference(setup, sc, x, j, dx, bands)
    plus, minus = copy(x), copy(x)
    plus[j] += dx
    minus[j] -= dx
    yp = forward(setup, R.trial_from_state(setup, sc.reference, plus); bands)
    ym = forward(setup, R.trial_from_state(setup, sc.reference, minus); bands)
    return (yp .- ym) ./ (2dx)
end

function atomic_json(path, data)
    mkpath(dirname(path))
    tmp = "$path.tmp.$(getpid())"
    open(tmp, "w") do io
        JSON3.pretty(io, data)
        println(io)
    end
    mv(tmp, path; force=false)
end

function provenance(setup, sc)
    return (; adapter_signature=SIGNATURE, scene_plan_sha256=setup.input.plan_sha,
            sc.obs_sha256, sc.aod_prior_sha256, sc.co2_prior_sha256)
end

function require_provenance(saved, expected)
    for (k, value) in pairs(expected)
        saved[k] == value || error("stale result or validation: $k")
    end
end

checkpath(idx) = joinpath(CHECK_DIR, "jacobian_$idx.json")

function check_jacobian(setup, idx)
    sc = R.scene_inputs(setup, idx)
    identity = provenance(setup, sc)
    if isfile(checkpath(idx))
        existing = JSON3.read(read(checkpath(idx)))
        require_provenance(existing, identity)
        existing.passed || error("existing Jacobian checks failed")
        return
    end
    trial = R.trial_from_state(setup, sc.reference, sc.xa)
    analytic = R.with_jacobian(setup, trial)
    exact = forward(setup, trial)
    sigma = sqrt.(sc.data.var)
    σstate = sqrt.(diag(sc.Sa))
    rms(x) = norm(x)/sqrt(length(x))
    parity = rms((analytic.measurement .- exact) ./ sigma)
    @info "Linearized / generating forward parity" scene=sc.reference.scene_id rms_noise_units=parity
    parity < 0.005 || error("analytic RT forward differs from generating forward")
    results = NamedTuple[]
    for j in eachindex(sc.xa)
        own = findfirst(ib -> j in R.surface_cols(ib), 1:3)
        bands = j in R.CO2 ? (2:3) :
                own !== nothing ? (own:own) : j >= R.AMP ? (1:1) : (1:3)
        sample = reduce(vcat, [collect(analytic.band_ranges[b]) for b in bands])
        if length(bands) != 3
            excluded = setdiff(1:length(exact), sample)
            all(iszero, analytic.jacobian[excluded,j]) ||
                error("unexpected cross-band Jacobian for $(R.STATE_NAMES[j])")
        end
        dx = j == 1 ? 0.5 : j in R.CO2 ? 1.0 : j in R.AOD ? 0.12 :
             j in R.Z0 ? 0.025 : j in R.SURF ? 0.002 : j == R.AMP ? 0.03 : 2e-4
        fd = difference(setup, sc, sc.xa, j, dx, bands)
        half_step = j in (1, R.AMP, R.GAM)
        fsmall = half_step ? difference(setup, sc, sc.xa, j, dx/2, bands) : fd
        w = σstate[j] ./ sigma[sample]
        a = analytic.jacobian[sample,j]
        err = rms((a .- fsmall) .* w)
        strength = rms(fsmall .* w)
        step_error = rms((fd .- fsmall) .* w)
        # The absolute term is in detector sigma per unit prior displacement.
        # Below that floor the retrieval cannot resolve Float32 differencing.
        tolerance = 0.004 + (half_step ? 0.02 : 0.04)*strength
        exact_zero = j == R.GAM && iszero(sc.xa[R.AMP])
        relative_error = norm(fsmall) > 0 ? norm(a .- fsmall)/norm(fsmall) : nothing
        strong_check = !half_step || exact_zero ||
            (relative_error !== nothing && relative_error <= 0.03)
        passed = err <= tolerance && step_error <= tolerance &&
                 strong_check && (!exact_zero || (all(iszero, a) && all(iszero, fsmall)))
        row = (; parameter=R.STATE_NAMES[j], step=dx, half_step, strength,
                 error=err, step_error, tolerance, relative_error, exact_zero, passed)
        push!(results, row)
        @info "Jacobian check" scene=sc.reference.scene_id row
    end
    whitened = (analytic.jacobian ./ sigma) * cholesky(Symmetric(sc.Sa)).L
    information_singular_values = svdvals(whitened)
    # This is a diagnostic of data information, not truncation of the OE state.
    data_directions_above_one = count(>(1), information_singular_values)
    passed = all(row -> row.passed, results)
    path = passed ? checkpath(idx) : joinpath(CHECK_DIR, "jacobian_$(idx)_failed_$(getpid()).json")
    atomic_json(path, (; identity..., passed, scene=sc.reference.scene_id, parity,
        prior_rank=rank(Symmetric(sc.Sa) ./ (σstate * σstate')),
        data_directions_above_one, information_singular_values, results))
    passed || error("Jacobian validation failed; production remains disabled: $path")
    @info "Full-state Jacobian validation passed" scene=sc.reference.scene_id path
end

function require_checks(setup)
    for idx in PILOTS
        report = JSON3.read(read(checkpath(idx)))
        require_provenance(report, provenance(setup, R.scene_inputs(setup, idx)))
        report.passed && length(report.results) == R.STATE_COUNT ||
            error("all full-state checks must pass")
    end
end

function write_fit(path, sc, identity, arm, member, result, history, dry_weights, failure)
    mkpath(dirname(path))
    tmp = "$path.tmp.$(getpid())"
    NCDataset(tmp, "c") do ds
        for (k, value) in pairs(identity)
            ds.attrib[string(k)] = value
        end
        ds.attrib["scene_id"] = sc.reference.scene_id
        ds.attrib["arm"] = arm
        ds.attrib["member"] = member
        ds.attrib["failure"] = failure
        ds.attrib["completed_iterations"] = length(history)
        defDim(ds, "parameter", R.STATE_COUNT)
        defDim(ds, "parameter_column", R.STATE_COUNT)
        defVar(ds, "parameter_name", R.STATE_NAMES, ("parameter",))
        defVar(ds, "prior_mean", sc.xa, ("parameter",))
        defVar(ds, "prior_covariance", sc.Sa, ("parameter", "parameter_column"))
        if result !== nothing
            defDim(ds, "sample", length(result.final_measurement))
            defVar(ds, "state", result.final_state, ("parameter",))
            defVar(ds, "posterior_covariance", result.posterior_covariance, ("parameter", "parameter_column"))
            defVar(ds, "averaging_kernel", result.averaging_kernel, ("parameter", "parameter_column"))
            defVar(ds, "model_radiance", result.final_measurement, ("sample",))
            defVar(ds, "measurement_jacobian", result.final_jacobian, ("sample", "parameter"))
            ds.attrib["outcome"] = result.outcome
            ds.attrib["converged"] = Int32(result.converged)
            ds.attrib["fit_quality_ok"] = Int32(result.fit_quality_ok)
            ds.attrib["xco2_ppm"] = dot(dry_weights, result.final_state[R.CO2])
            ds.attrib["xco2_truth_ppm"] = sc.reference.xco2_ppm
        end
        ds.attrib["retrieval_attempt_complete"] = Int32(1)
    end
    mv(tmp, path; force=false)
end

function fit_scene(setup, idx, members)
    sc = R.scene_inputs(setup, idx)
    identity = provenance(setup, sc)
    weights = R.decoded_profile(R.PROFILE[], sc.reference.xco2_ppm).weights
    initial = Ref{Union{Nothing,ForwardEvaluation}}(nothing)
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
    for member in members, arm in ("uncorrected", "round1p1")
        path = joinpath(ROOT_OUT, arm, "$(sc.reference.scene_id)_member$(lpad(member,2,'0')).nc")
        if isfile(path)
            NCDataset(path, "r") do ds
                require_provenance(ds.attrib, identity)
                ds.attrib["retrieval_attempt_complete"] == 1 ||
                    error("existing attempt is incomplete: $path")
            end
            continue
        end
        selected = arm == "uncorrected" ? sc.data.uncorr : sc.data.corr
        history = IterationRecord[]
        result, failure = nothing, ""
        @info "Starting fit" scene=sc.reference.scene_id member arm
        try
            result = solve_optimal_estimation(evaluate, selected[:,member], sc.data.var, sc.xa, sc.Sa;
                record_callback=rec -> push!(history, rec))
        catch err
            err isa InterruptException && rethrow()
            failure = sprint(showerror, err)
            @error "Fit failed" scene=sc.reference.scene_id member arm exception=(err,catch_backtrace())
        end
        write_fit(path, sc, identity, arm, member, result, history, weights, failure)
        @info "Published retrieval attempt" path converged=(result !== nothing && result.converged)
        result === nothing && error("failed fit recorded; investigate before continuing")
    end
end

function main(args)
    isempty(args) && error("usage: validate SCENE [SCENE ...] or fit [SCENE ...]")
    setup = R.initialize_elastic()
    if args[1] == "validate"
        for idx in (length(args) == 1 ? PILOTS : parse.(Int, args[2:end]))
            check_jacobian(setup, idx)
        end
    elseif args[1] == "fit"
        require_checks(setup)
        members = parse.(Int, split(get(ENV, "ROUND1_MEMBERS", "11,1,2,3,4,5,6,7,8,9,10"), ','))
        available = filter(i -> isfile(joinpath(R.ROUND1_OUT, "observations_round1",
            setup.input.states[i].scene_id * "_observations.nc")), eachindex(setup.input.states))
        candidates = isempty(args[2:end]) ? union([1,18], available) : parse.(Int,args[2:end])
        for idx in candidates
            fit_scene(setup, idx, members)
        end
    else
        error("unknown operation $(args[1])")
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main(ARGS)
