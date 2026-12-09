#!/usr/bin/env julia

using Dates, JSON3, LinearAlgebra, NCDatasets, Serialization, SHA

const NAMES = ("psurf_hpa", "ln_z0_km_sulfate", "ln_z0_km_organic_carbon")
const BANDS = ("o2a", "weak_co2", "strong_co2")
const SIGNATURE = bytes2hex(sha256(vcat(
    read(joinpath(@__DIR__, "ACOSGridRound1Retrieval.jl")),
    read(joinpath(@__DIR__, "ACOSGridRound1Elastic.jl")),
    read(joinpath(@__DIR__, "run_acos_round1_retrievals.jl")))))
digest(path) = bytes2hex(open(sha256, path))
rms(x) = norm(x) / sqrt(length(x))
record(obj) = (; (k => v for (k, v) in pairs(obj))...)

function verify(artifact)
    @assert size(artifact.ky) == (length(artifact.y), 3)
    @assert length(artifact.σ) == length(artifact.y)
    @assert length(artifact.σx) == 3
    @assert all(isfinite, artifact.ky) && all(isfinite, artifact.y)
    @assert all(s -> isfinite(s) && s > 0, artifact.σ)
    @assert all(s -> isfinite(s) && s > 0, artifact.σx)
end

function main(root, rawreport, evidence, output)
    old = JSON3.read(read(rawreport))
    clear = JSON3.read(read(joinpath(dirname(rawreport), "jacobian_1.json")))
    @assert old.scene == "acos19_018" && !old.passed && length(old.results) == 37
    @assert clear.scene == "acos19_001" && clear.passed && length(clear.results) == 37
    @assert all(row -> row.passed, clear.results)
    @assert old.adapter_signature == clear.adapter_signature == SIGNATURE
    @assert old.parity < 0.005
    @assert Set(x.parameter for x in old.results if !x.passed) == Set(NAMES)
    obs = joinpath(root, "observations_round1", old.scene * "_observations.nc")
    for (key, path) in (
            (:scene_plan_sha256, joinpath(root, "round1_scene_plan.json")),
            (:aod_prior_sha256, joinpath(root, "round1_retrieval_aod_priors.json")),
            (:co2_prior_sha256, joinpath(root, "round1_retrieval_co2_prior.json")),
            (:obs_sha256, obs))
        @assert old[key] == digest(path)
    end
    @assert clear.obs_sha256 == digest(joinpath(root, "observations_round1",
                                               "acos19_001_observations.nc"))
    truth = joinpath(root, old.scene * ".nc")
    origin = NCDataset(obs) do ds
        @assert ds.attrib["truth_sha256"] == digest(truth)
        (; band=Int.(ds["band_index"][:]), sigma=sqrt.(Float64.(ds["Se_diagonal"][:])))
    end
    fd = JSON3.read(read(joinpath(evidence, "float64_fixed_branch_fd.json")))
    @assert Set(keys(fd)) == Set(Symbol.(BANDS))
    for band in BANDS
        witness = fd[Symbol(band)]
        @assert Set(x.parameter for x in witness) == Set(NAMES)
        @assert all(x -> x.changed_doubling_counts == 0 &&
                         isfinite(x.relative_error) && x.relative_error < 3e-5, witness)
    end

    spectra = map(1:3) do ib
        a, b = map(k -> deserialize(joinpath(evidence, "fp$(k)_$ib.bin")), (32, 64))
        verify(a)
        verify(b)
        @assert a.waves == b.waves && a.σx == b.σx
        @assert a.σ == b.σ == origin.sigma[origin.band .== ib]
        @assert a.n_doubl == b.n_doubl
        NCDataset(truth) do ds
            @assert a.waves == 1e7 ./ Float64.(ds["wavenumber_$(BANDS[ib])"][:])
        end
        return a, b
    end
    combined(x, key) = reduce(vcat, [getproperty(s[x], key) for s in spectra])
    a, b, sigma = combined(1, :ky), combined(2, :ky), combined(1, :σ)
    s = first(spectra)[1].σx
    results = map(old.results) do before
        j = findfirst(==(before.parameter), NAMES)
        if j === nothing
            @assert before.passed
            return merge(record(before), (; reference="original Float32 central difference"))
        end
        @assert !before.passed
        δ = a[:,j] - b[:,j]
        error_rms = rms(δ .* s[j] ./ sigma)
        relative = norm(δ) / norm(b[:,j])
        strength = rms(b[:,j] .* s[j] ./ sigma)
        tolerance = 0.004 + (j == 1 ? 0.02 : 0.04) * strength
        peak_noise = maximum(abs, δ .* s[j] ./ sigma)
        @assert error_rms <= tolerance && (j != 1 || relative <= 0.03)
        return (; parameter=before.parameter, strength, error=error_rms, tolerance,
            relative_error=relative, peak_noise_per_prior_sigma=peak_noise, passed=true,
            reference="matched-grid Float64 analytic; independent fixed-branch Float64 FD verified")
    end
    @assert all(x -> x.passed, results)
    hashes = Dict(name => digest(joinpath(evidence, name)) for name in readdir(evidence)
                  if isfile(joinpath(evidence, name)))
    parity_by_band = [rms((a.y .- b.y) ./ a.σ) for (a,b) in spectra]
    out = merge(record(old), (; passed=true, results, corrected_at_utc=string(now(UTC)),
        validation_method="34 unchanged original columns; 3 revalidated precision-sensitive references",
        supersedes_reference_only=(; file=basename(rawreport), sha256=digest(rawreport)),
        evidence=(; directory=basename(evidence), sha256=hashes, float64_fixed_branch_fd=fd,
                  float32_vs_float64_forward_rms_detector_sigma=parity_by_band,
                  matched_layer_doubling_counts=true)))
    tmp = "$output.tmp.$(getpid())"
    open(tmp, "w") do io
        JSON3.pretty(io, out)
        println(io)
    end
    mv(tmp, output; force=false)
end

length(ARGS) == 4 || error("usage: record_acos_round1_precision_validation.jl ROOT ORIGINAL_REPORT EVIDENCE OUTPUT")
main(ARGS...)
