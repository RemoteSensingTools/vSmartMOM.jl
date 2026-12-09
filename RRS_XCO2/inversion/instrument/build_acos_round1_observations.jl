#!/usr/bin/env julia

# Build paired, bounded-uniform Round 1 observations from complete truth NetCDF files.
using Dates, JSON3, NCDatasets, SHA

include(joinpath(@__DIR__, "OCO2Noise.jl"))
include(joinpath(@__DIR__, "..", "RetrievalCases.jl"))
using .OCO2Noise
using .RetrievalCases: paired_uniform_draw, PERTURBED_REALIZATIONS, UNPERTURBED_INDEX

const ROUND1_ROOT = get(ENV, "ROUND1_OUT",
    joinpath(homedir(), "data", "XCO2_RRS_sensitivity", "new"))
const OBS_ROOT = get(ENV, "ROUND1_OBSERVATIONS_OUT", joinpath(ROUND1_ROOT, "observations_round1"))
const SNR_PATH = get(ENV, "ROUND1_SNR_COEFFICIENTS",
    joinpath(homedir(), "code", "github", "uni_vSmartMOM", "RRS_XCO2",
             "inversion", "instrument", "representative_snr_coefficients.nc"))
const OBS_SCHEMA = "acos19-round1-bounded-uniform-v1"
const RADIANCE_UNITS = "mW m-2 sr-1 nm-1"

digest(path) = bytes2hex(open(sha256, path))

function finite_vector(ds, name)
    a = Float64.(ds[name][:])
    all(isfinite, a) || error("nonfinite values in $name")
    return a
end

function read_truth(path, coefficients, plan_digest, approved_pressure)
    return NCDataset(path, "r") do ds
        ds.attrib["simulation_complete"] == 1 || error("incomplete truth: $path")
        ds.attrib["measurement_noise"] == "none" || error("input is not noiseless: $path")
        ds.attrib["scene_plan_sha256"] == plan_digest || error("truth has a different scene plan")
        ds.dim["layer"] == length(approved_pressure) - 1 ||
            error("truth layer count differs from the approved scene plan")
        stored_type = Base.nonmissingtype(eltype(ds["pressure_interface"]))
        finite_vector(ds, "pressure_interface") == Float64.(stored_type.(approved_pressure)) ||
            error("truth pressure interfaces differ from the approved scene plan")
        ds.attrib["sif_reference_wavelength_nm"] == 757 || error("stale SIF definition")
        scene = ds.attrib["scene_id"]
        scene == first(splitext(basename(path))) || error("scene ID differs from its filename")
        parts = map(enumerate(OCO2Noise.NOISE_BAND_SPECS)) do (k, spec)
            band = String(spec.name)
            lambda = finite_vector(ds, "wavelength_$band")
            truth = finite_vector(ds, "radiance_truth_$band")
            delta = finite_vector(ds, "delta_y_$band")
            ray = finite_vector(ds, "radiance_rayleigh_$band")
            corrected = finite_vector(ds, "radiance_corrected_$band")
            isapprox(truth .- delta, corrected; rtol=1e-12, atol=1e-12) &&
                isapprox(corrected, ray; rtol=1e-12, atol=1e-12) ||
                error("noiseless corrected spectrum does not close to Rayleigh in $band")
            k == 1 || all(iszero, delta) || error("unexpected correction in $band")
            coeff = coefficients[spec.name]
            lambda == coeff.wavelength || error("truth and SNR sampling differ in $band")
            stats = noise_statistics(lambda, truth, coeff.c_photon, coeff.c_background, spec)
            all(x -> isfinite(x) && x > 0, stats.variance_energy) ||
                error("invalid detector variance in $band")
            return (; lambda, truth, delta, corrected, stats, band_index=fill(Int8(k), length(lambda)))
        end
        return (; scene, parts, truth_revision=ds.attrib["source_revision"])
    end
end

function paired_measurements(parts, scene_index)
    unperturbed_uncorr = vcat([p.truth for p in parts]...)
    unperturbed_corr = vcat([p.corrected for p in parts]...)
    delta = vcat([p.delta for p in parts]...)
    sigma = vcat([p.stats.nen_energy for p in parts]...)
    draws = zeros(length(sigma), UNPERTURBED_INDEX)
    seeds = zeros(UInt64, UNPERTURBED_INDEX)
    for i in 1:PERTURBED_REALIZATIONS
        seeds[i] = RetrievalCases._pair_seed(RetrievalCases.DEFAULT_MASTER_SEED, scene_index, i)
        draws[:, i] .= paired_uniform_draw(seeds[i], length(sigma))
    end
    noise = sigma .* draws
    uncorr = unperturbed_uncorr .+ noise
    corr = unperturbed_corr .+ noise
    @assert maximum(abs, draws) <= sqrt(3.0)
    @assert all(iszero, noise[:, UNPERTURBED_INDEX])
    @assert uncorr[:, UNPERTURBED_INDEX] == unperturbed_uncorr
    @assert corr[:, UNPERTURBED_INDEX] == unperturbed_corr
    @assert isapprox(uncorr .- delta, corr; rtol=1e-12, atol=1e-12)
    return (; unperturbed_uncorr, unperturbed_corr, delta, sigma, draws, seeds, noise, uncorr, corr)
end

function build_observation(path, coefficients, plan_digest, snr_digest, approved_pressure)
    truth = read_truth(path, coefficients, plan_digest, approved_pressure)
    truth_digest = digest(path)
    outfile = joinpath(OBS_ROOT, truth.scene * "_observations.nc")
    if isfile(outfile)
        NCDataset(outfile, "r") do ds
            ds.attrib["observation_complete"] == 1 &&
                ds.attrib["observation_schema"] == OBS_SCHEMA &&
                ds.attrib["truth_sha256"] == truth_digest &&
                ds.attrib["snr_coefficients_sha256"] == snr_digest ||
                error("existing observations differ in provenance: $outfile")
        end
        @info "Verified existing observations" scene=truth.scene
        return outfile
    end
    m = paired_measurements(truth.parts, parse(Int, last(split(truth.scene, '_'))))
    tmp = outfile * ".tmp." * string(getpid())
    try
        NCDataset(tmp, "c") do ds
            defDim(ds, "sample", length(m.sigma))
            defDim(ds, "member", UNPERTURBED_INDEX)
            sample = ("sample",)
            ensemble = ("sample", "member")
            defVar(ds, "member_index", Int8.(1:UNPERTURBED_INDEX), ("member",))
            defVar(ds, "random_seed_uint64", m.seeds, ("member",))
            defVar(ds, "noise_injected", Int8.(m.seeds .!= 0), ("member",))
            defVar(ds, "wavelength_nm", vcat([p.lambda for p in truth.parts]...), sample;
                attrib=Dict("units"=>"nm"))
            defVar(ds, "band_index", vcat([p.band_index for p in truth.parts]...), sample)
            defVar(ds, "below_min_ms", Int8.(vcat([p.stats.below_min_ms for p in truth.parts]...)), sample)
            defVar(ds, "above_max_ms", Int8.(vcat([p.stats.above_max_ms for p in truth.parts]...)), sample)
            for (name, data) in (
                ("noiseless_uncorrected", m.unperturbed_uncorr),
                ("noiseless_corrected", m.unperturbed_corr),
                ("delta_y", m.delta), ("noise_standard_deviation", m.sigma))
                defVar(ds, name, data, sample; attrib=Dict("units"=>RADIANCE_UNITS))
            end
            defVar(ds, "Se_diagonal", m.sigma .^ 2, sample;
                attrib=Dict("units"=>"(mW m-2 sr-1 nm-1)^2"))
            defVar(ds, "normalized_noise_draw", m.draws, ensemble; attrib=Dict("units"=>"1"))
            for (name, data) in (("injected_measurement_noise", m.noise),
                                 ("measurement_uncorrected", m.uncorr),
                                 ("measurement_corrected", m.corr))
                defVar(ds, name, data, ensemble; attrib=Dict("units"=>RADIANCE_UNITS))
            end
            ds.attrib["observation_schema"] = OBS_SCHEMA
            ds.attrib["scene_id"] = truth.scene
            ds.attrib["band_order"] = "o2a weak_co2 strong_co2"
            ds.attrib["noise_distribution"] = "independent Uniform(-sqrt(3),sqrt(3)) draws; members 1-10"
            ds.attrib["noise_policy"] = "one detector covariance from uncorrected truth, one shared injected vector per pair"
            ds.attrib["dynamic_range_policy"] = "flag only; no channels removed or clipped"
            ds.attrib["unperturbed_member"] = Int32(UNPERTURBED_INDEX)
            ds.attrib["correction"] = "corrected = uncorrected - (ICab + IRRS - IRayl)"
            ds.attrib["truth_path"] = abspath(path)
            ds.attrib["truth_sha256"] = truth_digest
            ds.attrib["truth_source_revision"] = truth.truth_revision
            ds.attrib["scene_plan_sha256"] = plan_digest
            ds.attrib["snr_coefficients_sha256"] = snr_digest
            ds.attrib["builder_sha256"] = digest(@__FILE__)
            ds.attrib["created_utc"] = string(now(UTC))
            ds.attrib["observation_complete"] = Int32(1)
        end
        mv(tmp, outfile; force=false)
    finally
        isfile(tmp) && rm(tmp)
    end
    @info "Published paired Round 1 observations" scene=truth.scene pairs=UNPERTURBED_INDEX outfile
    return outfile
end

function main()
    coefficients = read_representative_snr_coefficients(SNR_PATH)
    raw_plan = read(joinpath(ROUND1_ROOT, "round1_scene_plan.json"))
    plan = JSON3.read(raw_plan)
    plan_digest = bytes2hex(sha256(raw_plan))
    approved_pressure = plan.surface_pressure_hpa .* plan.pressure_interface_fractions
    snr_digest = digest(SNR_PATH)
    mkpath(OBS_ROOT)
    paths = isempty(ARGS) ? sort!(filter(p -> occursin(r"^acos19_\d{3}\.nc$", basename(p)),
        readdir(ROUND1_ROOT; join=true))) : ARGS
    for path in paths
        build_observation(path, coefficients, plan_digest, snr_digest, approved_pressure)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
