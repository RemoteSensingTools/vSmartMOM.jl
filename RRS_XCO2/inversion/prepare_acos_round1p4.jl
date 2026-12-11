#!/usr/bin/env julia

include("ACOSRound1p4.jl")
const W = ACOSRound1p4
const L = W.Archive
using Dates, JSON3, NCDatasets, TOML

const OBS_SCHEMA = "acos19-round1p4-blind-v1"

function write_json(path, params)
    open(path, "w") do io
        JSON3.pretty(io, params)
        println(io)
    end
end

function build_scene(release, scene, d, archive_path)
    record = release.originals[scene]
    oldpath = joinpath(release.root, "observations_round1", scene * "_observations.nc")
    truthpath = joinpath(release.root, scene * ".nc")
    L.same(L.digest(oldpath) == record.observations.sha256 &&
        L.digest(truthpath) == record.truth.sha256, "changed truth or observation source")
    y, noise, var, bands, wave, seeds = NCDataset(oldpath, "r") do ds
        L.same(ds["member_index"][:] == collect(L.MEMBERS), "invalid members")
        Float64.(ds["measurement_uncorrected"][:,:]), Float64.(ds["injected_measurement_noise"][:,:]),
        Float64.(ds["Se_diagonal"][:]), Int.(ds["band_index"][:]), Float64.(ds["wavelength_nm"][:]),
        UInt64.(ds["random_seed_uint64"][:])
    end
    o2 = findall(==(1),bands)
    λ = wave[o2]
    L.same(o2 == collect(1:934) && λ == W.Instrument.synthetic_grid(W.Instrument.band_spec(:o2a)) &&
        all(iszero, noise[:,11]) && all(>(0),var), "unexpected signed detector layout")
    target = W.warped(λ,d)
    exact, closure = NCDataset(truthpath, "r") do ds
        op = W.Detector(ds["wavenumber_o2a"][:], ds["analyzer_o2a"][:])
        truth = Float64.(ds["stokes_cabannes_o2a"][:,:]) + Float64.(ds["stokes_rrs_o2a"][:,:])
        signal = W.scalar(op,truth)
        nominal = vec(W.convolve(op,reshape(signal,:,1),λ).y)
        error = maximum(abs, nominal - y[o2,11])
        L.same(error <= 2e-9, "unwarped A-band does not reproduce original observations: $scene")
        # Preserve the exact archived bytes in the zero-warp control.
        observed = all(iszero,d) ? y[o2,11] : vec(W.convolve(op,reshape(signal,:,1),target).y)
        observed, error
    end
    ytmp = copy(y)
    y[o2,:] .= exact .+ noise[o2,:]
    if all(iszero,d)
        L.same(y == ytmp, "zero-warp control changed the archived observation")
    end
    NCDataset(archive_path, "c") do ds
        ds.attrib["scene_id"] = scene
        ds.attrib["observation_schema"] = OBS_SCHEMA
        ds.attrib["original_obs_sha256"] = record.observations.sha256
        ds.attrib["observation_complete"] = 1
        defDim(ds,"sample",length(bands))
        defDim(ds,"member",length(L.MEMBERS))
        defVar(ds,"wavelength_nominal_nm",wave,("sample",))
        defVar(ds,"band_index",Int32.(bands),("sample",))
        defVar(ds,"member_index",Int32.(L.MEMBERS),("member",))
        defVar(ds,"random_seed_uint64",seeds,("member",))
        defVar(ds,"Se_diagonal",var,("sample",))
        defVar(ds,"measurement",y,("sample","member"))
    end
    return (; scene, file=basename(archive_path), sha256=L.digest(archive_path),
        original_obs_sha256=record.observations.sha256, closure)
end

function prepare(reference, design_path, destination)
    release = L.open_release(reference)
    L.read_audit(release)
    L.same(release.m.arm == "round1p3", "requires audited Round 1.3 source archive")
    design = TOML.parsefile(design_path)
    design["schema"] == "acos19-round1p4-injections-v1" || error("wrong injection schema")
    assigned = Dict{String,Any}()
    for row in design["injection"]
        d = Float64.(row["d_nm"])
        length(d) == 3 && all(isfinite,d) || error("three finite centered coefficients required")
        origin = row["origin"]
        origin in ("zero_control", "orbit_affine", "flight_scale_affine", "synthetic_stress") ||
            error("unknown injection origin")
        (!(origin in ("orbit_affine", "flight_scale_affine")) || iszero(d[3])) &&
            (origin != "zero_control" || all(iszero,d)) || error("injection contradicts its label")
        scenes = row["scenes"] == "all" ? sort(collect(keys(release.originals))) : row["scenes"]
        scenes isa AbstractVector || error("scenes must be a list or all")
        for scene in scenes
            haskey(release.originals,scene) && !haskey(assigned,scene) || error("unknown or duplicate scene $scene")
            assigned[scene] = (; d, origin, source=String(row["source"]))
        end
    end
    isempty(assigned) && error("no assigned scenes")
    out = abspath(destination)
    !ispath(out) || error("refusing to replace $out")
    mkpath(dirname(out))
    mktempdir(dirname(out)) do scratch
        payload = mkdir(joinpath(scratch,"release"))
        blind = mkdir(joinpath(payload,"observations"))
        validation = mkdir(joinpath(payload,"injection_truth"))
        scenes = map(sort(collect(keys(assigned)))) do scene
            choice = assigned[scene]
            record = build_scene(release,scene,choice.d,joinpath(blind,scene*".nc"))
            write_json(joinpath(validation,scene*".json"), (; record.scene, d_nm=choice.d,
                original_abc=collect(W.original_coefficients(choice.d)), choice.origin, choice.source,
                truth_sha256=release.originals[scene].truth.sha256, observation_sha256=record.sha256))
            record
        end
        write_json(joinpath(blind,"manifest.json"), (; schema=OBS_SCHEMA, created_utc=string(now(UTC)),
            archive_sha256=release.manifest_sha256, builder_sha256=L.digest(@__FILE__), scenes))
        cp(design_path,joinpath(validation,"injections.toml"))
        mv(payload,out; force=false)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && prepare(ARGS...)
