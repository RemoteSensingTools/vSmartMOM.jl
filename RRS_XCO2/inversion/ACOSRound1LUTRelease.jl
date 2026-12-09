module ACOSRound1LUTRelease

using Dates, JSON3, LinearAlgebra, NCDatasets, SHA
include("instrument/SyntheticOCO2.jl")
using .SyntheticOCO2

const SCHEMA = "acos19-round1-lut-observations-v1"
const LUT_SHA = "502a3070ff6db5041285222172a2584e89c7845dca8841adf21538097b1fe1b2"
const MEMBERS = 1:11
const ALBEDOS = ["o2a_P0", "o2a_P1", "o2a_P2"]
const SOURCE_FILES = ("ACOSGridRound1Retrieval.jl", "ACOSGridRound1Elastic.jl", "run_acos_round1_retrievals.jl")
digest(path) = bytes2hex(open(sha256, path))
same(condition, message) = condition || error(message)

function check_metadata(got, want)
    for (key, value) in pairs(want)
        # JSON3 uses symbols; the NetCDF attribute dictionary also accepts them.
        same(got[key] == value, "provenance mismatch: $key")
    end
end

function open_release(directory)
    dir = realpath(directory)
    path = joinpath(dir, "manifest.json")
    m = JSON3.read(read(path))
    same(m.schema == SCHEMA && m.arm in ("round1p2", "round1p3") && m.lut_sha256 == LUT_SHA,
         "not a supported Round 1 LUT observation release")
    root = realpath(m.round1_root)
    archive = joinpath(root, "retrievals_round1", "provenance_2026-12-09", "round1_run_manifest.json")
    same(digest(archive) == m.base_manifest_sha256, "wrong Round 1 base manifest")
    base = JSON3.read(read(archive))
    signature = bytes2hex(sha256(reduce(vcat, (read(joinpath(@__DIR__, f)) for f in SOURCE_FILES))))
    same(m.adapter_signature == base.source.retrieval_adapter_signature == signature,
         "different signed Round 1 adapter")
    for (k, filename) in ((:scene_plan, "round1_scene_plan.json"),
                          (:aod_prior, "round1_retrieval_aod_priors.json"),
                          (:co2_prior, "round1_retrieval_co2_prior.json"))
        same(digest(joinpath(root, filename)) == base.inputs[k].sha256 == m[Symbol(k, "_sha256")],
             "mismatched Round 1 input: $filename")
    end
    plan = JSON3.read(read(joinpath(root, "round1_scene_plan.json")))
    scenes = Dict(r.scene => r for r in m.scenes)
    originals = Dict(r.scene => r for r in base.scenes)
    truth = Dict(r.scene_id => r for r in plan.scenes)
    same(length(m.scenes) == 80 && keys(scenes) == keys(originals) == keys(truth), "wrong scene census")
    return (; dir, m, root, scenes, originals, truth, plan, manifest_sha256=digest(path),
            source_commit=base.source.archive_commit)
end

function scene_identity(release, scene)
    m = release.m
    return (; scene_id=scene, m.adapter_signature, m.scene_plan_sha256,
            m.aod_prior_sha256, m.co2_prior_sha256,
            obs_sha256=release.originals[scene].observations.sha256)
end

function stored_scene(release, scene)
    m = release.m
    entry = release.scenes[scene]
    path = joinpath(release.dir, scene * ".nc")
    identity = scene_identity(release, scene)
    same(entry.file == basename(path) && entry.original_obs_sha256 == identity.obs_sha256
         && digest(path) == entry.sha256, "scene payload checksum mismatch: $scene")
    same([r.member for r in entry.members] == collect(MEMBERS), "wrong release member order")
    return NCDataset(path, "r") do ds
        check_metadata(ds.attrib, (; identity..., arm=m.arm, correction_schema=SCHEMA, lut_sha256=LUT_SHA,
            release_scene_complete=1, truth_sha256=release.originals[scene].truth.sha256,
            pressure_hpa=1000, sza_deg=30, vza_deg=0, raz_deg=0))
        flags = ds["ready"][:]
        same(all(x -> x in (0, 1), flags), "invalid readiness flag")
        ready = flags .== 1
        same(ready == [r.status == "ready" for r in entry.members]
             && ds["member_index"][:] == collect(MEMBERS), "wrong readiness mask or member order")
        y = Float64.(ds["measurement_corrected"][:,:])
        d = Float64.(ds["correction"][:,:])
        var = Float64.(ds["Se_diagonal"][:])
        b = Int.(ds["band_index"][:])
        w = Float64.(ds["wavelength_nm"][:])
        n = length(b)
        same(size(y) == size(d) == (n, 11) && length(var) == length(w) == n && sum(b .== 1) == 934,
             "invalid release sample layout")
        for j in MEMBERS
            if ready[j]
                same(all(isfinite, y[:,j]) && all(isfinite, d[:,j]) && all(iszero, d[b .!= 1,j]),
                     "invalid or non-O2 correction: $scene member $j")
            else
                same(all(isnan, y[:,j]) && all(isnan, d[:,j]), "unavailable member contains a correction")
            end
        end
        (; identity, ready, entries=entry.members, y, d, var, band=b, wave=w,
           inputs=(; noise=Float64.(ds["injected_measurement_noise"][:,:]),
                    seeds=UInt64.(ds["random_seed_uint64"][:]), nu=Float64.(ds["source_wavenumber"][:]),
                    analyzer=Float64.(ds["analyzer_coefficients"][:]), basis=(ds.attrib["basis_low_cm1"], ds.attrib["basis_high_cm1"]),
                    p=Float64.(ds["albedo_coefficients"][:,:]), rho=Float64.(ds["lut_albedo"][:,:]),
                    delta=Float64.(ds["delta_stokes"][:,:,:])))
    end
end

function albedo_source(release, scene, item, identity)
    if release.m.arm == "round1p2"
        row = release.truth[scene]
        same(item.albedo_source == "truth" && item.status == "ready", "1.2 must use truth reflectance")
        return (; status="ready", p=Float64.(release.plan.surface_legendre_coefficients[Symbol(row.surface)].o2a))
    end
    file = joinpath("uncorrected", scene * "_member" * lpad(item.member, 2, '0') * ".nc")
    same(item.albedo_source == "uncorrected_fit" && item.fit_path == file, "wrong 1.3 albedo source")
    if item.status == "unpublished_uncorrected"
        # This is an immutable inventory. A fit may have appeared since it was frozen.
        same(!haskey(item, :fit_sha256), "unpublished member has a source hash")
        return (; status=item.status, p=nothing)
    end
    path = joinpath(release.root, "retrievals_round1", file)
    same(digest(path) == item.fit_sha256, "uncorrected albedo source changed: $file")
    return NCDataset(path, "r") do ds
        check_metadata(ds.attrib, (; identity..., arm="uncorrected", member=item.member, retrieval_attempt_complete=1))
        if !isempty(ds.attrib["failure"])
            return (; status="uncorrected_solver_error", p=nothing)
        elseif ds.attrib["converged"] != 1
            return (; status="uncorrected_nonconverged", p=nothing)
        elseif ds.attrib["fit_quality_ok"] != 1
            return (; status="uncorrected_quality_rejected", p=nothing)
        end
        state = Dict(zip(ds["parameter_name"][:], Float64.(ds["state"][:])))
        same(length(state) == 37 && all(isfinite, values(state)), "invalid uncorrected state: $file")
        (; status="fit_passed", p=[state[k] for k in ALBEDOS])
    end
end

function lut_stencil(path)
    same(digest(path) == LUT_SHA, "wrong pinned LUT")
    return NCDataset(path, "r") do ds
        same(ds["psurf"][:] == [1000] && ds["sif_on"][:] == [0] &&
             ds.attrib["vza_deg"] == ds.attrib["vaz_deg"] == 0 &&
             all(iszero, ds["SIF0"][:]) && all(iszero, ds["tau_aer"][:]) &&
             ds["stokes_index"][:] == [1, 2, 3], "wrong LUT inputs")
        sza = Float64.(ds["sza"][:])
        k = searchsortedfirst(sza, 30)
        same(1 < k <= length(sza), "solar zenith angle unsupported")
        mu0, mu1 = cosd(sza[k-1]), cosd(sza[k])
        w = (mu0-cosd(30)) / (mu0-mu1)
        fields = ("stokes_cabannes", "stokes_rrs", "stokes_rayleigh")
        pieces = map(fields) do key
            v = ds[key]
            same(Tuple(dimnames(v)) == ("psurf", "sif", "albedo", "sza", "stokes", "wn"),
                 "unexpected LUT Stokes layout")
            # Form Delta from the interpolated spectra in a different grouping to Python.
            (1-w) .* Float64.(v[1,1,:,k-1,:,:]) .+ w .* Float64.(v[1,1,:,k,:,:])
        end
        nu, rho = Float64.(ds["wn"][:]), Float64.(ds["albedo"][:])
        same(all(>(0), diff(nu)) && all(>(0), diff(rho)), "unordered LUT axes")
        return (; nu, rho, delta=pieces[1] .+ pieces[2] .- pieces[3])
    end
end

poly(p, x) = p[1] + p[2]*x + p[3]*(3*x*x-1)/2

function audit_case(release, stencil, scene)
    c = stored_scene(release, scene)
    t = c.inputs
    root = release.root
    original = joinpath(root, "observations_round1", scene * "_observations.nc")
    truth = joinpath(root, scene * ".nc")
    same(digest(original) == c.identity.obs_sha256 &&
         digest(truth) == release.originals[scene].truth.sha256, "original Round 1 files changed")
    NCDataset(truth, "r") do ds
        basis = ds["wavenumber_o2a"][:]
        same((first(basis), last(basis)) == t.basis &&
             Float64.(ds["analyzer_o2a"][:]) == t.analyzer, "wrong surface basis or analyzer")
    end
    mask = c.band .== 1
    same(c.wave[mask] == synthetic_grid(band_spec(:o2a)), "detector wavelengths differ from Julia O2 grid")
    NCDataset(original, "r") do ds
        same(c.var == ds["Se_diagonal"][:] && c.band == ds["band_index"][:] &&
             c.wave == ds["wavelength_nm"][:] && t.noise == ds["injected_measurement_noise"][:,:] &&
             t.seeds == ds["random_seed_uint64"][:], "release changed detector, weights, seeds or noise")
        original_y = ds["measurement_uncorrected"][:,:]
        for j in MEMBERS
            if c.ready[j]
                same(c.y[:,j] == original_y[:,j] - c.d[:,j], "correction sign, count or CO2-band difference")
            end
        end
    end
    selected = findall(n -> first(t.basis) <= n <= last(t.basis), stencil.nu)
    same(t.nu == stencil.nu[selected], "release does not use all native LUT nodes on the original band")
    lo_basis, hi_basis = t.basis
    x = @. 2 * (t.nu - lo_basis) / (hi_basis - lo_basis) - 1
    stokes_error = instrument_error = 0.0
    for j in MEMBERS
        item = c.entries[j]
        source = albedo_source(release, scene, item, c.identity)
        if source.p === nothing
            same(item.status == source.status && !c.ready[j] && !haskey(item, :coefficients),
                 "member without valid source entered correction")
            continue
        end
        p = source.p
        same(t.p[:,j] == p == Float64.(item.coefficients), "wrong albedo coefficients for member $j")
        rho = poly.(Ref(p), x)
        bounds = [-1.0, 1.0]
        if p[3] != 0 && abs(p[2] / (3p[3])) < 1
            push!(bounds, -p[2] / (3p[3]))
        end
        physical(v) = first(stencil.rho) <= v <= last(stencil.rho)
        in_domain = all(physical, poly.(Ref(p), bounds)) && all(physical, rho)
        if !in_domain
            same(release.m.arm == "round1p3" && item.status == "retrieved_albedo_out_of_domain" && !c.ready[j],
                 "out-of-domain albedo accepted")
            continue
        end
        same(item.status == "ready" && c.ready[j] && isapprox(rho, t.rho[:,j]; rtol=0, atol=3e-15),
             "wrong reflectance spectrum")
        expected = Matrix{Float64}(undef, 3, length(rho))
        for i in eachindex(rho)
            hi = clamp(searchsortedfirst(stencil.rho, rho[i]), 2, length(stencil.rho))
            lo = hi - 1
            ratio = (rho[i]-stencil.rho[lo]) / (stencil.rho[hi]-stencil.rho[lo])
            expected[:,i] .= (1-ratio) .* stencil.delta[lo,:,selected[i]] .+
                             ratio .* stencil.delta[hi,:,selected[i]]
        end
        e = maximum(abs, expected - t.delta[:,:,j])
        same(e <= 5e-13, "independent LUT Stokes interpolation failed: $scene member $j ($e)")
        y = process_stokes_spectrum(1e7 ./ t.nu, expected, t.analyzer, band_spec(:o2a))
        e2 = maximum(abs, y - c.d[mask,j])
        same(e2 <= 2e-11, "independent Julia instrument convolution failed: $scene member $j ($e2)")
        stokes_error = max(stokes_error, e)
        instrument_error = max(instrument_error, e2)
    end
    return (; ready=count(c.ready), stokes_error, instrument_error)
end

validator_signature() = bytes2hex(sha256(vcat(read(@__FILE__), read(joinpath(@__DIR__, "instrument", "SyntheticOCO2.jl")))))

function read_audit(release)
    a = JSON3.read(read(joinpath(release.dir, "observation_audit.json")))
    check_metadata(a, (; manifest_sha256=release.manifest_sha256, validator_signature=validator_signature(), passed=true))
    same(a.ready == release.m.counts.ready && a.scene_count == 80, "wrong validated scene census")
    return a
end

function validate_all(directory)
    release = open_release(directory)
    path = joinpath(release.dir, "observation_audit.json")
    same(!ispath(path), "refusing to replace an existing release audit")
    stencil = lut_stencil(release.m.lut_file)
    checked = [audit_case(release, stencil, s) for s in sort!(collect(keys(release.scenes)))]
    ready = sum(r.ready for r in checked)
    same(ready > 0 && ready == release.m.counts.ready, "bad readiness count")
    report = (; passed=true, release.manifest_sha256, validator_signature=validator_signature(),
               scene_count=length(checked), ready, validated_at_utc=string(now(UTC)),
               maximum_stokes_error=maximum(r.stokes_error for r in checked),
               maximum_detector_error=maximum(r.instrument_error for r in checked))
    tmp = path * ".tmp.$(getpid())"
    open(tmp, "w") do io
        JSON3.pretty(io, report)
        println(io)
    end
    mv(tmp, path; force=false)
    @info "Round 1 LUT observation audit passed" path report
    return report
end

end # module

abspath(PROGRAM_FILE) == abspath(@__FILE__) && ACOSRound1LUTRelease.validate_all(only(ARGS))
