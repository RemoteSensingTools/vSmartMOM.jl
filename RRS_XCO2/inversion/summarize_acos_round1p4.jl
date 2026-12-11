#!/usr/bin/env julia

include("ACOSRound1p4.jl")
const W = ACOSRound1p4
const L = W.Archive
using JSON3, NCDatasets, Statistics

function summarize14(release, fits, report)
    ispath(report) && error("refusing to replace $report")
    manifest = JSON3.read(read(joinpath(release,"observations","manifest.json")))
    manifest.schema == "acos19-round1p4-blind-v1" || error("wrong observation release")
    manifest_sha = L.digest(joinpath(release,"observations","manifest.json"))
    header = "scene,member,arm,injection_kind,status,converged,fit_quality_ok,xco2_truth_ppm,xco2_fit_ppm,grid_rms_pm,grid_max_abs_pm,fit_abc_a_nm,fit_abc_b,fit_abc_c_per_nm,dispersion_ak_diag0,dispersion_ak_diag1,dispersion_ak_diag2"
    lines = String[header]
    for row in manifest.scenes
        truth = JSON3.read(read(joinpath(release,"injection_truth",row.scene*".json")))
        truth.scene == row.scene && truth.observation_sha256 == row.sha256 ||
            error("injection truth and signed observation do not match")
        λ = W.Instrument.synthetic_grid(W.Instrument.band_spec(:o2a))
        target = W.warped(λ,Float64.(truth.d_nm))
        for member in L.MEMBERS, arm in ("warped_rayleigh","round1p4")
            path = joinpath(fits,arm,row.scene*"_member"*lpad(member,2,'0')*".nc")
            result = if isfile(path)
                NCDataset(path,"r") do ds
                    L.check_metadata(ds.attrib,(; scene_id=row.scene, arm, member,
                        blinded_obs_sha256=row.sha256, observation_manifest_sha256=manifest_sha,
                        retrieval_attempt_complete=1))
                    if !isempty(ds.attrib["failure"])
                        label = ds.attrib["out_of_domain_trial"] == 1 ? "domain_failure" : "solver_failure"
                        return (label,ntuple(_ -> "",12)...)
                    end
                    retrieved = Float64.(ds["wavelength_fitted_o2a_nm"][:])
                    displacement = 1e3 .* (retrieved-target)
                    d = Float64.(ds["state"][38:40])
                    retrieved == W.warped(λ,d) || error("saved detector and state disagree")
                    return ("saved", ds.attrib["converged"], ds.attrib["fit_quality_ok"],
                        ds.attrib["xco2_truth_ppm"], ds.attrib["xco2_ppm"],
                        sqrt(mean(abs2,displacement)), maximum(abs,displacement),
                        W.original_coefficients(d)..., ds.attrib["dispersion_averaging_kernel_diagonal"]...)
                end
            else
                ("missing",ntuple(_ -> "",12)...)
            end
            push!(lines, join((row.scene,member,arm,truth.origin,result...),','))
        end
    end
    open(report,"w") do io
        foreach(row -> println(io,row),lines)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && summarize14(ARGS...)
