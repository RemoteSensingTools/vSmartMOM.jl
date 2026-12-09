#!/usr/bin/env julia

using JSON3, NCDatasets, Test
include("ACOSRound1LUTRelease.jl")
const QC = ACOSRound1LUTRelease

function mutation(change!, release, expected)
    scene = "acos19_001"
    mktempdir() do dir
        f = joinpath(dir, scene * ".nc")
        cp(joinpath(release.dir, basename(f)), f)
        NCDataset(change!, f, "a")
        manifest = Dict(pairs(release.m))
        manifest[:scenes] = [r.scene == scene ? merge(Dict(pairs(r)), Dict(:sha256 => QC.digest(f))) : r
                             for r in release.m.scenes]
        open(joinpath(dir, "manifest.json"), "w") do io
            JSON3.write(io, manifest)
        end
        r = QC.open_release(dir)
        @test_throws expected QC.audit_case(r, STENCIL, scene)
    end
end

const RELEASE = QC.open_release(only(ARGS))
const STENCIL = QC.lut_stencil(RELEASE.m.lut_file)

@testset "Imperfect-correction observation audit" begin
    @test QC.read_audit(RELEASE).ready == 880
    mutation(RELEASE, ErrorException("correction sign, count or CO2-band difference")) do ds
        delta = ds["correction"][:,11]
        j = argmax(abs.(delta))
        ds["measurement_corrected"][j,11] += 2delta[j]
    end
    mutation(RELEASE, ErrorException("invalid or non-O2 correction: acos19_001 member 11")) do ds
        j = findfirst(==(2), ds["band_index"][:])
        ds["correction"][j,11] = 0.01
        ds["measurement_corrected"][j,11] -= 0.01
    end
    mutation(RELEASE, ErrorException("release changed detector, weights, seeds or noise")) do ds
        ds["injected_measurement_noise"][1,1] += 0.01
    end
    mutation(RELEASE, ErrorException("wrong albedo coefficients for member 11")) do ds
        ds["albedo_coefficients"][1,11] += 0.01
    end
end
