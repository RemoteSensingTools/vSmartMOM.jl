#!/usr/bin/env julia

include("run_acos_round1_retrievals.jl")
include("ACOSRound1p4.jl")
const W = ACOSRound1p4
const L = W.Archive
using TOML

const DISPERSION = (R.STATE_COUNT+1):(R.STATE_COUNT+3)
const NAMES14 = [R.STATE_NAMES; collect(W.DISPERSION_NAMES)]
const ARMS14 = ("warped_rayleigh", "round1p4")
parity_gate14(::Type{Float32}) = 0.03
parity_gate14(::Type{Float64}) = 0.005
const SIGNATURE14 = bytes2hex(sha256(reduce(vcat, (read(joinpath(@__DIR__, f))
    for f in ("run_acos_round1p4.jl", "ACOSRound1p4.jl", "OptimalEstimation.jl", "ACOSRound1LUTRelease.jl",
              "instrument/SyntheticOCO2.jl")))))

function dispersion_prior(path, nominal, ops)
    p = TOML.parsefile(path)
    Set(keys(p)) == Set(("schema", "covariance_nm2", "max_abs_nm", "rationale")) &&
        p["schema"] == "acos19-round1p4-dispersion-prior-v1" && !isempty(p["rationale"]) ||
        error("provide only the independent dispersion covariance, bounds and rationale")
    cov = Matrix{Float64}(reduce(hcat,p["covariance_nm2"])')
    size(cov) == (3,3) && issymmetric(cov) && all(isfinite,cov) && isposdef(Symmetric(cov)) ||
        error("dispersion prior must be a positive-definite 3x3 covariance [nm^2]")
    bounds = Float64.(p["max_abs_nm"])
    length(bounds)==3 && all(x -> isfinite(x) && x>0,bounds) || error("invalid dispersion bounds")
    for signs in Iterators.product((-1,1),(-1,1),(-1,1))
        centers = W.warped(nominal,bounds .* collect(signs))
        foreach(op -> W.check_support(op,centers), ops)
    end
    return (; cov, bounds, sha256=L.digest(path))
end

function stokes_tangents(setup,trial,ib)
    ν = setup.grids[ib]
    width = ib == 1 ? R.O2_WIDTH : R.CO2_WIDTH
    stokes = zeros(R.FT,3,length(ν))
    jac = zeros(Float64,3,length(ν),R.STATE_COUNT)
    for lo in 1:width:length(ν)
        rows = lo:min(lo+width-1,length(ν))
        stokes[:,rows], jac[:,rows,:] = R.chunk_jacobian(setup,trial,ib,ν[rows])
    end
    return stokes,jac
end

function evaluate14(setup,sc,case,op,corr,prior,x,corrected)
    d = x[DISPERSION]
    all(abs.(d) .<= prior.bounds) || throw(W.OutsideDomain("trial exceeds dispersion bounds"))
    p = x[R.surface_cols(1)]
    W.check_albedo(p,first(corr.ρ),last(corr.ρ)) # same feasible domain in both arms
    centers = W.warped(case.nominal,d)
    W.check_support(op,centers)
    W.check_support(corr.op,centers)
    trial = R.trial_from_state(setup,sc.reference,x[1:R.STATE_COUNT])
    exact = R.evaluate_elastic(setup,trial)
    K = zeros(length(case.var),length(NAMES14))
    y = zeros(length(case.var))
    for (ib,spec) in enumerate(R.BAND_SPECS)
        r = case.ranges[ib]
        stokes,jac = stokes_tangents(setup,trial,ib)
        if ib == 1
            columns = hcat(W.scalar(op,stokes),W.scalar(op,exact[ib].stokes),
                (W.scalar(op,view(jac,:,:,j)) for j in 1:R.STATE_COUNT)...)
            z = W.convolve(op,columns,centers)
            a,e = z.y[:,1], z.y[:,2]
            K[r,1:R.STATE_COUNT] = z.y[:,3:end]
            dy = z.dy[:,2]
            if corrected
                c = W.corrected_band(corr,p,centers)
                e += c.y
                a += c.y
                dy += c.dλ
                K[r,R.surface_cols(1)] .+= c.dp
            end
            K[r,DISPERSION] = dy .* W.dispersion_basis(case.nominal)
        else
            w = R.RRSXCO2Common.wavelengths_nm(Float64.(setup.grids[ib]))
            μ = setup.coefficients[spec.name]
            a = R.detector(setup.grids[ib],stokes,μ,spec)
            e = exact[ib].measurement
            K[r,1:R.STATE_COUNT] = R.process_stokes_jacobian(w,jac,μ,spec)
        end
        parity = norm((a-e) ./ sqrt.(case.var[r])) / sqrt(length(r))
        gate = parity_gate14(R.FT)
        if R.FT == Float32 && 0.005 <= parity < gate
            @info "Round 1.4 parity above the original limit" scene=sc.reference.scene_id band=spec.name parity gate
        end
        parity < gate ||
            error("analytic and exact elastic forward evaluation disagree in band $ib (RMS=$parity, gate=$gate detector sigmas)")
        y[r] = e
    end
    return ForwardEvaluation(y,K,case.ranges)
end

function write14(path, sc, identity, arm, member, xa, Sa, case, result, history, failure, domain_failure)
    mkpath(dirname(path))
    tmp = "$path.tmp.$(getpid())"
    NCDataset(tmp,"c") do ds
        for (k,v) in pairs(identity)
            ds.attrib[string(k)] = v
        end
        ds.attrib["scene_id"] = sc.reference.scene_id
        ds.attrib["arm"] = arm
        ds.attrib["member"] = member
        ds.attrib["failure"] = failure
        ds.attrib["completed_iterations"] = length(history)
        ds.attrib["out_of_domain_trial"] = Int32(domain_failure)
        defDim(ds,"parameter",length(xa))
        defDim(ds,"parameter_column",length(xa))
        defVar(ds,"parameter_name",NAMES14,("parameter",))
        defVar(ds,"prior_mean",xa,("parameter",))
        defVar(ds,"prior_covariance",Sa,("parameter","parameter_column"))
        if result !== nothing
            n = length(result.final_measurement)
            defDim(ds,"sample",n)
            defDim(ds,"o2_sample",length(case.nominal))
            state = result.final_state
            defVar(ds,"state",state,("parameter",))
            defVar(ds,"posterior_covariance",result.posterior_covariance,("parameter","parameter_column"))
            defVar(ds,"averaging_kernel",result.averaging_kernel,("parameter","parameter_column"))
            defVar(ds,"model_radiance",result.final_measurement,("sample",))
            defVar(ds,"measurement_jacobian",result.final_jacobian,("sample","parameter"))
            defVar(ds,"wavelength_fitted_o2a_nm",W.warped(case.nominal,state[DISPERSION]),("o2_sample",))
            scaled_K = (result.final_jacobian ./ sqrt.(case.var)) * cholesky(Symmetric(Sa)).L
            sv = svdvals(scaled_K)
            defVar(ds,"prior_and_noise_scaled_singular_value",sv,("parameter",))
            ds.attrib["numerical_jacobian_rank"] = count(>(sv[1]*1e-8),sv)
            ds.attrib["data_directions_above_prior"] = count(>(1),sv)
            ds.attrib["dispersion_averaging_kernel_diagonal"] = diag(result.averaging_kernel)[DISPERSION]
            ds.attrib["converged"] = Int32(result.converged)
            ds.attrib["fit_quality_ok"] = Int32(result.fit_quality_ok)
            ds.attrib["outcome"] = result.outcome
            ds.attrib["band_reduced_chi_squared"] = result.final_band_chi_squared
            w = R.decoded_profile(R.PROFILE[],sc.reference.xco2_ppm).weights
            ds.attrib["xco2_ppm"] = dot(w,state[R.CO2])
            ds.attrib["xco2_truth_ppm"] = sc.reference.xco2_ppm
        end
        ds.attrib["retrieval_attempt_complete"] = Int32(1)
    end
    mv(tmp,path;force=false)
end

function fit14(setup,sc,case,op,corr,prior,identity,out,members; qualified=Dict())
    xa = [sc.xa; zeros(3)]
    Sa = zeros(length(xa),length(xa))
    Sa[1:R.STATE_COUNT,1:R.STATE_COUNT] = sc.Sa
    Sa[DISPERSION,DISPERSION] = prior.cov
    for arm in ARMS14
        initial = Ref{Union{Nothing,ForwardEvaluation}}(nothing)
        function evaluate(x)
            build() = evaluate14(setup,sc,case,op,corr,prior,x,arm=="round1p4")
            return x == xa ? (initial[] === nothing ? (initial[]=build()) : initial[]) : build()
        end
        for member in members
            scene = sc.reference.scene_id
            path = joinpath(out,arm,scene*"_member"*lpad(member,2,'0')*".nc")
            key = (scene,arm,member)
            if haskey(qualified,key)
                L.digest(path) == qualified[key] || error("published pilot changed: $path")
                @info "Reusing validated pilot" scene member arm
                continue
            end
            if isfile(path)
                NCDataset(path,"r") do ds
                    require_provenance(ds.attrib,(; identity...,scene_id=scene,arm,member,retrieval_attempt_complete=1))
                    isempty(ds.attrib["failure"]) || ds.attrib["out_of_domain_trial"] == 1 ||
                        error("preserved unexpected failure; inspect before resuming: $path")
                end
                continue
            end
            @info "Starting Round 1.4 fit" scene member arm
            history = IterationRecord[]
            result, failure, rejected = nothing, "", false
            try
                result = solve_optimal_estimation(evaluate,case.y[:,member],case.var,xa,Sa;
                    record_callback=rec -> push!(history,rec))
            catch err
                err isa InterruptException && rethrow()
                failure = sprint(showerror,err)
                rejected = err isa W.OutsideDomain
                @error "Round 1.4 fit did not finish" scene member arm exception=(err,catch_backtrace())
            end
            write14(path,sc,identity,arm,member,xa,Sa,case,result,history,failure,rejected)
            @info "Published Round 1.4 attempt" scene member arm outcome=(result === nothing ? nothing : result.outcome) failure
            result === nothing && !rejected && error("recorded unexpected fit failure; refusing to continue")
        end
    end
end

function pilot14(setup,sc,case,op,corr,prior,identity,out,index)
    fit14(setup,sc,case,op,corr,prior,identity,out,[11])
    scene = sc.reference.scene_id
    checks = map(ARMS14) do arm
        path = joinpath(out,arm,scene*"_member11.nc")
        passed = NCDataset(path,"r") do ds
            isempty(ds.attrib["failure"]) && ds.attrib["converged"] == ds.attrib["fit_quality_ok"] == 1
        end
        (; arm, sha256=L.digest(path), passed)
    end
    passed = all(r -> r.passed,checks)
    report = joinpath(out,"validation","pilot_$index.json")
    !isfile(report) && atomic_json(report,(; identity..., scene, passed,checks))
    passed || error("validation pilots did not pass: $report")
end

function qualified_pilots14(out,load_case,revision)
    q = JSON3.read(read(joinpath(out,"qualification.json")))
    require_provenance(q,(; schema="round1p4-float32-qualification-v1",production_commit=revision,
        rt_precision=string(R.FT),parity_gate=parity_gate14(R.FT)))
    R.FT == Float32 || error("the archived qualification is for Float32 only")
    L.digest(q.comparison_path) == q.comparison_sha256 || error("precision comparison changed")
    comparison = JSON3.read(read(q.comparison_path))
    comparison.matched_inputs_verified || error("unmatched precision fits")
    for fp in (:Float32,:Float64), arm in Symbol.(ARMS14)
        st = comparison.statuses[fp][arm]
        (st.converged && st.fit_quality_ok && isempty(st.gate_failed)) || error("unqualified precision fit")
    end
    keys_common = (:adapter_signature,:scene_plan_sha256,:obs_sha256,:aod_prior_sha256,
        :co2_prior_sha256,:observation_manifest_sha256,:dispersion_prior_sha256,:lut_sha256,:blinded_obs_sha256)
    hashes = Dict{Tuple{String,String,Int},String}()
    for i in PILOTS
        sc,_,id = load_case(i)
        scene = sc.reference.scene_id
        for arm in ARMS14
            check = only(c for c in q.checks if c.scene == scene && c.arm == arm)
            link = joinpath(out,arm,scene*"_member11.nc")
            islink(link) && realpath(link) == realpath(check.path) ||
                error("archived pilot must retain its original provenance")
            L.digest(link) == check.sha256 || error("archived pilot changed: $link")
            NCDataset(link,"r") do ds
                require_provenance(ds.attrib,(; scene_id=scene,arm,member=11,retrieval_attempt_complete=1,
                    round1p4_commit=q.tested_commit,round1p4_signature=q.tested_signature,
                    converged=1,fit_quality_ok=1,failure=""))
                require_provenance(ds.attrib,NamedTuple{keys_common}(map(k->id[k],keys_common)))
                i == 18 && require_provenance(ds.attrib,(; rt_precision="Float32",parity_gate=parity_gate14(Float32)))
            end
            hashes[(scene,arm,11)] = check.sha256
        end
    end
    length(q.checks) == length(hashes) || error("unexpected qualification entries")
    @info "Round 1.4 qualification verified" original=q.tested_commit current=revision reused=length(hashes)
    return hashes
end

function retrieval14(args)
    length(args) >= 6 || error("usage: pilot|fit BASE_RELEASE OBSERVATIONS DISPERSION_PRIOR OUT INDEX...")
    mode, base, observations, priorpath, out = args[1:5]
    mode in ("pilot","fit") || error("unknown mode")
    ids = parse.(Int,args[6:end])
    all(i -> 1<=i<=80,ids) && allunique(ids) || error("invalid scene assignment")
    mode == "pilot" && !all(i -> i in PILOTS,ids) && error("pilot scenes are 001 and 018")
    release = L.open_release(base)
    L.read_audit(release)
    L.same(release.m.arm=="round1p3" && realpath(R.ROUND1_OUT)==release.root, "wrong source release")
    manifest_path = joinpath(observations,"manifest.json")
    manifest = JSON3.read(read(manifest_path))
    L.same(manifest.schema=="acos19-round1p4-blind-v1" && manifest.archive_sha256==release.manifest_sha256,
        "wrong observation release")
    repo = realpath(joinpath(@__DIR__,"..",".."))
    L.same(realpath(pkgdir(R.vSmartMOM)) == repo, "wrong vSmartMOM installation")
    run(`git -C $repo diff --quiet $(release.source_commit) -- src ext Project.toml RRS_XCO2/config RRS_XCO2/scripts RRS_XCO2/inversion/OptimalEstimation.jl RRS_XCO2/inversion/instrument/SyntheticOCO2.jl`)
    paths = ["RRS_XCO2/inversion/" * f for f in ("ACOSRound1p4.jl","run_acos_round1p4.jl")]
    run(pipeline(`git -C $repo ls-files --error-unmatch -- $paths`; stdout=devnull))
    run(`git -C $repo diff --quiet HEAD -- $paths`)
    revision = readchomp(`git -C $repo rev-parse HEAD`)
    setup = R.initialize_elastic()
    require_checks(setup)
    ν = setup.grids[1]
    anchor = R.RRSXCO2Common.surface_basis_grids(R.FT)[1]
    L.same(extrema(anchor)==extrema(ν),"unexpected O2 albedo anchor")
    analyzer = setup.coefficients[:o2a]
    op = W.Detector(ν,analyzer)
    corr = W.Correction(L.lut_stencil(release.m.lut_file),extrema(anchor),analyzer)
    nominal = W.Instrument.synthetic_grid(W.Instrument.band_spec(:o2a))
    prior = dispersion_prior(priorpath,nominal,(op,corr.op))
    qualification_path = joinpath(out,"qualification.json")
    inputs = (; round1p4_commit=revision, round1p4_signature=SIGNATURE14,
               observation_manifest_sha256=L.digest(manifest_path),
               dispersion_prior_sha256=prior.sha256, lut_sha256=release.m.lut_sha256,
               rt_precision=string(R.FT), parity_gate=parity_gate14(R.FT),
               qualification_sha256=isfile(qualification_path) ? L.digest(qualification_path) : "")
    function load_case(i)
        sc = R.scene_inputs(setup,i)
        case = W.blinded_case(observations,manifest,release,sc.reference.scene_id,sc.obs_sha256,sc.data)
        id = (; provenance(setup,sc)..., inputs..., blinded_obs_sha256=case.sha256)
        return sc,case,id
    end
    qualified = Dict{Tuple{String,String,Int},String}()
    if mode == "fit" && isfile(qualification_path)
        qualified = qualified_pilots14(out,load_case,revision)
    elseif mode == "fit"
        for i in PILOTS
            sc,_,identity = load_case(i)
            p = JSON3.read(read(joinpath(out,"validation","pilot_$i.json")))
            require_provenance(p,(; identity...,scene=sc.reference.scene_id,passed=true))
            for check in p.checks
                check.arm in ARMS14 && check.passed || error("wrong pilot arm")
                f = joinpath(out,check.arm,sc.reference.scene_id*"_member11.nc")
                L.digest(f)==check.sha256 || error("pilot output identity changed")
            end
            [r.arm for r in p.checks] == collect(ARMS14) || error("incomplete pilot gate")
        end
    end
    for i in ids
        sc,case,id = load_case(i)
        if mode == "pilot"
            pilot14(setup,sc,case,op,corr,prior,id,out,i)
        else
            fit14(setup,sc,case,op,corr,prior,id,out,[11; collect(1:10)];qualified)
        end
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && retrieval14(ARGS)
