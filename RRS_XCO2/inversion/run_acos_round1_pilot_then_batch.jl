#!/usr/bin/env julia

include("run_acos_round1_retrievals.jl")

module PairedObservations
include("instrument/build_acos_round1_observations.jl")
end

const PILOT_INDEX = 18
const PILOT_MEMBER = 11
const PILOT_ARMS = ("uncorrected", "round1p1")
const ALL_MEMBERS = [11; collect(1:10)]
obs_path(scene) = joinpath(R.ROUND1_OUT, "observations_round1", scene * "_observations.nc")

function verify_noiseless_pair(sc)
    NCDataset(obs_path(sc.reference.scene_id), "r") do ds
        sc.data.uncorr[:,PILOT_MEMBER] == ds["noiseless_uncorrected"][:] ||
            error("uncorrected pilot is not the noiseless member")
        sc.data.corr[:,PILOT_MEMBER] == ds["noiseless_corrected"][:] ||
            error("corrected pilot is not the noiseless member")
        index = ds["band_index"][:]
        ranges = map(1:3) do band
            samples = findall(==(band), index)
            isempty(samples) && error("missing pilot band $band")
            first(samples):last(samples)
        end
        reduce(vcat, collect.(ranges)) == collect(eachindex(index)) ||
            error("pilot bands are not contiguous")
        return ranges
    end
end

function inspect_pilot(setup, sc, ranges, arm)
    path = joinpath(ROOT_OUT, arm, sc.reference.scene_id * "_member11.nc")
    return NCDataset(path, "r") do ds
        attrs = ds.attrib
        require_provenance(attrs, provenance(setup, sc))
        attrs["retrieval_attempt_complete"] == 1 && attrs["scene_id"] == sc.reference.scene_id &&
            attrs["arm"] == arm && attrs["member"] == PILOT_MEMBER || error("wrong pilot fit: $path")
        failure = String(attrs["failure"])
        isempty(failure) || return (; arm, path, passed=false, failure)
        x = Float64.(ds["state"][:])
        y = Float64.(ds["model_radiance"][:])
        K = Float64.(ds["measurement_jacobian"][:,:])
        covariance = Float64.(ds["posterior_covariance"][:,:])
        averaging_kernel = Float64.(ds["averaging_kernel"][:,:])
        finite = all(a -> all(isfinite, a), (x, y, K, covariance, averaging_kernel))
        finite || return (; arm, path, passed=false, failure="nonfinite output")

        anchors = R.RRSXCO2Common.surface_basis_grids(R.FT)
        albedo_ranges = map(1:3) do ib
            coeff = Tuple(x[R.surface_cols(ib)])
            extrema(R.band_surface(coeff, anchors[ib], setup.grids[ib]).albedo)
        end
        # This screens outputs; it does not constrain the solver or disallow signed SIF.
        positive_finite(a) = all(z -> isfinite(z) && z > 0, a)
        physical = x[1] > 0 && positive_finite(x[R.CO2]) &&
            positive_finite(exp.(x[R.AOD])) && positive_finite(exp.(x[R.Z0])) &&
            all(r -> 0 <= first(r) <= last(r) <= 1, albedo_ranges)
        measured = (arm == "uncorrected" ? sc.data.uncorr : sc.data.corr)[:,PILOT_MEMBER]
        chi = band_reduced_chi_squared(measured - y, sc.data.var, ranges)
        converged = attrs["converged"] == 1
        fit_quality_ok = attrs["fit_quality_ok"] == 1 &&
            all(<(OESettings().maximum_band_chi_squared), chi)
        data_singular_values = svdvals((K ./ sqrt.(sc.data.var)) * cholesky(Symmetric(sc.Sa)).L)
        return (; arm, path, passed=converged && fit_quality_ok && physical, converged,
                fit_quality_ok, physical, chi_squared=chi, albedo_ranges,
                iterations=attrs["completed_iterations"], outcome=attrs["outcome"],
                xco2_ppm=attrs["xco2_ppm"], truth_xco2_ppm=attrs["xco2_truth_ppm"],
                psurf_hpa=x[1], sif_at_757_nm=x[R.AMP],
                retained_state_count=length(x), data_directions_above_one=count(>(1), data_singular_values),
                data_singular_values)
    end
end

function pilot_then_batch()
    isempty(ARGS) || error("this driver does not accept scene or member overrides")
    setup = R.initialize_elastic()
    require_checks(setup)
    sc = R.scene_inputs(setup, PILOT_INDEX)
    ranges = verify_noiseless_pair(sc)
    @info "Starting matched noiseless pilot" scene=sc.reference.scene_id member=PILOT_MEMBER
    fit_scene(setup, PILOT_INDEX, [PILOT_MEMBER])
    checks = [inspect_pilot(setup, sc, ranges, arm) for arm in PILOT_ARMS]
    passed = all(c -> c.passed, checks)
    report = joinpath(CHECK_DIR, "pilot_pair_018_member11.json")
    identity = provenance(setup, sc)
    if isfile(report)
        recorded = JSON3.read(read(report))
        require_provenance(recorded, identity)
        recorded.passed == passed || error("pilot outcome changed relative to $report")
    else
        atomic_json(report, (; identity..., scene=sc.reference.scene_id,
            member=PILOT_MEMBER, noise="none", passed, checks))
    end
    @info "Matched pilot acceptance" passed report checks
    passed || error("pilot did not pass in both arms; batch not started")

    @info "Completing paired observation files using the existing Round 1 noise model"
    PairedObservations.main()
    states = setup.input.states
    length(states) == 80 && all(s -> isfile(obs_path(s.scene_id)), states) ||
        error("full batch not started: expected 80 paired observation files")
    @info "Starting full Round 1 batch" scenes=length(states) members=ALL_MEMBERS arms=PILOT_ARMS
    for idx in eachindex(states)
        fit_scene(setup, idx, ALL_MEMBERS)
    end
    @info "Full Round 1 batch finished"
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && pilot_then_batch()
