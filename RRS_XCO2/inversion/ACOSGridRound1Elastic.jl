module ACOSGridRound1Elastic

# Import the actual truth forward-model builders without running main_round1.
include(joinpath(@__DIR__, "..", "scripts", "run_acos_round1_truth.jl"))

struct ElasticTrial
    reference::Round1State
    psurf::Float64
    co2_vmr::Vector{FT}
    aod550::NTuple{3,Float64}
    log_z0_km::Union{Nothing,NTuple{3,Float64}}
    coeff::NTuple{3,NTuple{3,Float64}}
    sif_amplitude::Float64
    sif_gamma::Float64
end

function set_common!(params, trial::ElasticTrial)
    # Keep the configured angular resolution per scene fixed, not a function
    # of whether a fitted log-AOD happens to give a tiny positive loading.
    set_common!(params, trial.reference)
    params.p = CoreRT.surface_pressure_interfaces(
        CoreRT.FixedAltitudeGrid(), PROFILE[].p, trial.psurf)
    length(trial.co2_vmr) == length(params.T) ||
        throw(DimensionMismatch("one fitted CO2 VMR is required per ACOS layer"))
    all(c -> isfinite(c) && c > 0, trial.co2_vmr) ||
        throw(ArgumentError("nonpositive or nonfinite trial CO2 VMR"))
    params.absorption_params.vmr["CO2"] = copy(trial.co2_vmr)
    aerosols = params.scattering_params.rt_aerosols
    for (i, aer) in enumerate(aerosols)
        τ = FT(trial.aod550[i])
        isfinite(τ) && τ >= 0 || throw(ArgumentError("invalid trial aerosol depth"))
        aer.τ_ref = τ
        if trial.log_z0_km !== nothing
            aer.profile = LogNormal(FT(trial.log_z0_km[i]), aer.profile.σ)
        end
    end
    return params
end

function elastic_sources(ν, trial, iband, solar_T)
    iband != 1 && return last(round1_sources(ν, 0.0, solar_T))
    a, γ = trial.sif_amplitude, trial.sif_gamma
    a >= 0 && γ == SIF_GAMMA && return last(round1_sources(ν, a, solar_T))
    F0, _ = source_set(ν, false, solar_T)
    L = [a * (757^2 / 1e7) * (SIF_NU_REF / n) *
         (1 + γ * (n - SIF_NU_REF)) for n in Float64.(ν)]
    flux = zeros(FT, size(F0))
    flux[1, :] .= FT.(π .* L)
    return SolarBeam(F₀=F0) + SurfaceSIF(SIF₀=flux)
end

function initialize_elastic()
    input = round1_input()
    params = load_parameters(; float_type=FT, architecture=:GPU, nstreams=AEROSOL_NSTREAMS)
    PROFILE[] = acos_profile(params)
    CUDA.functional() || error("CUDA unavailable")
    CUDA.device!(DEVICE)
    return (; input, grids=output_grids(), solar_T=solar_interpolator(),
            coefficients=read_representative_coefficients(ANALYZER))
end

"""Use the exact no-Raman spectral grids and model builders of the truth run."""
function evaluate_elastic(setup, trial::ElasticTrial; bands=eachindex(setup.grids))
    return map(bands) do iband
        band = setup.grids[iband]
        width = iband == 1 ? O2_WIDTH : CO2_WIDTH
        out = zeros(FT, 3, length(band))
        for lo in 1:width:length(band)
            keep = lo:min(lo + width - 1, length(band))
            ν = band[keep]
            model = iband == 1 ? build_o2(trial, band, ν) :
                                build_co2(trial, iband, band, ν)
            sources = elastic_sources(ν, trial, iband, setup.solar_T)
            out[:,keep] = toa3(CoreRT.rt_run_toa(model; i_band=1, sources))
        end
        spec = BAND_SPECS[iband]
        y = detector(band, out, setup.coefficients[spec.name], spec)
        return (; stokes=out, measurement=y)
    end
end

function truth_trial(reference)
    profile = decoded_profile(PROFILE[], reference.xco2_ppm)
    return ElasticTrial(reference, PREF, profile.vmr, reference.aod550, nothing,
                        reference.coeff, reference.sif_amplitude, SIF_GAMMA)
end

function validate_elastic_closure(setup, idx)
    reference = setup.input.states[idx]
    path = joinpath(ROUND1_OUT, reference.scene_id * ".nc")
    trial = truth_trial(reference)
    elapsed = @elapsed result = evaluate_elastic(setup, trial)
    NCDataset(path, "r") do ds
        ds.attrib["simulation_complete"] == 1 || error("incomplete truth file")
        ds.attrib["scene_id"] == reference.scene_id || error("wrong scene ID")
        ds.attrib["scene_plan_sha256"] == setup.input.plan_sha || error("wrong truth plan")
        for (iband, calculated) in enumerate(result)
            band = String(BAND_SPECS[iband].name)
            ds["wavenumber_$band"][:] == collect(setup.grids[iband]) ||
                error("wrong truth grid for $band")
            reference_stokes = Float64.(ds["stokes_rayleigh_$band"][:, :])
            reference_y = Float64.(ds["radiance_corrected_$band"][:])
            abs_stokes = maximum(abs, calculated.stokes .- reference_stokes)
            abs_y = maximum(abs, calculated.measurement .- reference_y)
            stokes_scale = maximum(abs, reference_stokes)
            y_scale = maximum(abs, reference_y)
            @info "Elastic closure" scene=reference.scene_id band abs_stokes abs_y rel_stokes=abs_stokes/stokes_scale rel_y=abs_y/y_scale
            # Float32 evaluation, including possible independent GPU compilation.
            abs_stokes <= 5e-6 * stokes_scale && abs_y <= 5e-6 * y_scale ||
                error("known-state elastic radiance does not match saved truth")
        end
    end
    @info "Elastic closure pilot passed" scene=reference.scene_id wall_seconds=elapsed
    return nothing
end

end # module ACOSGridRound1Elastic
