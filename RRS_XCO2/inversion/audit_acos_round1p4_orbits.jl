#!/usr/bin/env julia

using HDF5, LinearAlgebra, SHA, Statistics, TOML

const ORBITS = ((37214, "TallVeg"), (42610, "Himalayas"), (41856, "Sahara"), (45442, "Andes"))
const CENTER_NM, HALFSPAN_NM = 765.0, 7.0

function summarize(x)
    ps = (0.05, 0.25, 0.50, 0.75, 0.95)
    return Dict("quantiles" => collect(quantile(x, ps)), "probabilities" => collect(ps))
end

function audit(l1, l2)
    return h5open(l1, "r") do a
        h5open(l2, "r") do b
            ids = read(a["SoundingGeometry/sounding_id"])
            lookup = Dict(ids[i] => i for i in CartesianIndices(ids) if ids[i] > 0)
            sids = read(b["RetrievalHeader/sounding_id"])
            outcome = read(b["RetrievalResults/outcome_flag"])
            fields = ("offset_apriori", "spacing_apriori", "offset", "spacing")
            p0, s0, p1, s1 = map(k -> read(b["DispersionResults/dispersion_$(k)_o2"]), fields)
            valid = findall(i -> outcome[i] == 1 && haskey(lookup, sids[i]) &&
                all(isfinite, (p0[i], s0[i], p1[i], s1[i])) &&
                0.7 < p0[i] < 0.8 && 0.7 < p1[i] < 0.8 &&
                0 < s0[i] < 5e-5 && 0 < s1[i] < 5e-5, eachindex(sids))
            isempty(valid) && error("no quality-screened matched soundings: $l2")

            # Express L2 fitted-minus-prior affine changes on the PRIOR
            # wavelength axis. There is no L1-vs-L2 Doppler subtraction here.
            scale = s1[valid] ./ s0[valid] .- 1
            d0 = 1e3 .* (p1[valid] .- p0[valid]) .+ (CENTER_NM .- 1e3 .* p0[valid]) .* scale
            d1 = HALFSPAN_NM .* scale
            indices = valid[unique(round.(Int, range(1, length(valid); length=min(128, length(valid)))))]
            pixel, wave = b["SpectralParameters/sample_indexes"], b["SpectralParameters/wavelength"]
            dispersion = read(a["InstrumentHeader/dispersion_coef_samp"])
            size(dispersion) == (6, 8, 3) || error("unrecognized L1B dispersion layout")
            diagnostics = map(indices) do j
                w = Float64.(wave[:,j])
                k = Float64.(pixel[:,j])
                mask = (0.7 .< w) .& (w .< 0.8) .& (1 .<= k) .& (k .<= 1016)
                w, k = w[mask], k[mask]
                length(w) >= 100 && allunique(k) || error("unexpected O2 detector samples in $l2")
                nominal = 1000 .* (p0[j] .+ s0[j] .* k)
                fitted = 1000 .* (p1[j] .+ s1[j] .* k)
                u = (nominal .- CENTER_NM) ./ HALFSPAN_NM
                res = 1000 .* w .- fitted
                q = hcat(ones(length(u)), u, u.^2) \ res
                footprint = lookup[sids[j]][1]
                l1_nominal = 1000 .* evalpoly.(k, Ref(Tuple(dispersion[:,footprint,1])))
                # These two are convention diagnostics, NOT curvature injections.
                return (norm(res)/sqrt(length(w)), q[3], norm(1000 .* w .- l1_nominal)/sqrt(length(w)))
            end
            return Dict(
                "l1b" => basename(l1), "l2" => basename(l2),
                "quality_matched_soundings" => length(valid), "spectral_samples_checked" => length(indices),
                "offset_pm" => summarize(1e3 .* d0), "stretch_pm" => summarize(1e3 .* d1),
                "offset_stretch_correlation" => cor(d0, d1),
                "l2_wavelength_minus_affine_fit_rms_pm" => summarize(1e3 .* first.(diagnostics)),
                "l2_wavelength_minus_affine_quadratic_pm" => summarize(1e3 .* getindex.(diagnostics, 2)),
                "l2_wavelength_minus_raw_l1_rms_pm" => summarize(1e3 .* last.(diagnostics)),
                "l1b_bytes" => filesize(l1), "l2_bytes" => filesize(l2))
        end
    end
end

function main(data, report)
    isfile(report) && error("refusing to replace orbit audit: $report")
    rows = Dict()
    for (orbit, location) in ORBITS
        l1 = only(filter(f -> startswith(f, "oco2_L1bScND_$(orbit)a_"), readdir(data)))
        rows[location] = audit(joinpath(data,l1), joinpath(data,"Nadir_$(orbit)_$location.h5"))
        @info "Orbit dispersion audit" orbit location matched=rows[location]["quality_matched_soundings"]
    end
    open(report,"w") do io
        TOML.print(io, Dict("scheme" => "l2-fitted-minus-prior-affine-v1", "center_nm" => CENTER_NM,
            "halfspan_nm" => HALFSPAN_NM, "curvature_calibration_available" => false, "orbits" => rows))
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main(ARGS...)
