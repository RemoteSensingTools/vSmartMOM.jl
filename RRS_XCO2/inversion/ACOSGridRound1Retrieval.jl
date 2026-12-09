module ACOSGridRound1Retrieval

include("ACOSGridRound1Elastic.jl")
include("OptimalEstimation.jl")
using .ACOSGridRound1Elastic: ElasticTrial, initialize_elastic, evaluate_elastic,
    decoded_profile, FT, PROFILE, SIF_NU_REF, SIF_GAMMA, SPECIES, AOD550_ON, ROUND1_OUT,
    O2_WIDTH, CO2_WIDTH, AEROSOL_NSTREAMS, set_common!, source_set, elastic_sources,
    select_band!, band_surface, RRSXCO2Common, BAND_SPECS, detector, process_stokes_jacobian
using .OptimalEstimation
using CUDA, JSON3, LinearAlgebra, NCDatasets, Printf, SHA, vSmartMOM, vSmartMOM.CoreRT
using vSmartMOM.InelasticScattering: noRS

const CO2 = 2:20
const AOD = 21:23
const Z0 = 24:26
const SURF = 27:35
const AMP = 36
const GAM = 37
const STATE_COUNT = 37
const BAND_LABELS = ("o2a", "weak_co2", "strong_co2")
surface_cols(band) = (first(SURF) + 3*(band-1)):(first(SURF) + 3*band-1)
const STATE_NAMES = ["psurf_hpa"; [@sprintf("co2_ppm_layer%02d", i) for i in 1:19];
    ["ln_aod760_$s" for s in SPECIES]; ["ln_z0_km_$s" for s in SPECIES];
    ["$(b)_P$i" for b in BAND_LABELS for i in 0:2]; "A757"; "gamma"]

struct Round1SIF <: CoreRT.AbstractSource
    ν::Vector{FT}
    amplitude::Float64
    gamma::Float64
end
CoreRT._linearized_source_supported(::Round1SIF) = true
CoreRT.surface_sif_parameter_count(::Round1SIF) = 2
function CoreRT.prepare_source(s::Round1SIF, T::Type, nstokes::Integer, nν::Integer, array_type)
    length(s.ν) == nν || throw(DimensionMismatch("wrong SIF grid"))
    ν = Float64.(s.ν)
    δ = ν .- SIF_NU_REF
    scale = (π * 757^2 / 1e7) .* (SIF_NU_REF ./ ν)
    flux = zeros(T, nstokes, nν)
    tangent = zeros(T, nstokes, nν, 2)
    flux[1,:] .= T.(scale .* s.amplitude .* (1 .+ s.gamma .* δ))
    tangent[1,:,1] .= T.(scale .* (1 .+ s.gamma .* δ))
    tangent[1,:,2] .= T.(scale .* s.amplitude .* δ)
    dev, ddev = array_type(flux), array_type(tangent)
    return CoreRT.PreparedSurfaceSIF{T,typeof(dev),typeof(ddev)}(dev, ddev, 2)
end

CoreRT.supports_linearized_surface(::CoreRT.LambertianSurfaceSpectrum) = true

# In elastic RT each wavelength's local albedo has one independent
# tangent. Apply the full-band polynomial weights after monochromatic RT.
function CoreRT.create_surface_layer!(::noRS, surface::CoreRT.LambertianSurfaceSpectrum{T},
        layer::CoreRT.AddedLayer, dlayer::CoreRT.AddedLayerLin,
        iparam::Int, sfi, m::Int, pol, qp, τ, dτ, F0, arch) where {T}
    CoreRT.create_surface_layer!(surface, layer, sfi, m, pol, qp, τ, arch; F₀=F0)
    fill!(layer.j₀⁺, zero(T))
    for a in (dlayer.ap_ṙ⁻⁺, dlayer.ap_ṙ⁺⁻, dlayer.ap_ṫ⁺⁺, dlayer.ap_ṫ⁻⁻,
              dlayer.ap_J̇₀⁺, dlayer.ap_J̇₀⁻)
        fill!(a, zero(T))
    end
    m == 0 || return CoreRT.synchronize_if_gpu()
    arr = CoreRT.array_type(arch)
    rows = 1:pol.n:size(layer.r⁻⁺, 1)
    n = size(layer.r⁻⁺, 1)
    unit = zeros(T, n, n)
    unit[rows,rows] .= T(2)
    weighted = arr(unit) .* reshape(qp.qp_μN .* qp.wt_μN, 1, :)
    @views dlayer.ap_ṙ⁻⁺[:,:,:,iparam] .= reshape(weighted, n, n, 1)
    if sfi
        qp.external_solar || error("Round 1 uses external-solar integration")
        direct = CoreRT._direct_solar_at_surface(F0, T, pol, qp, τ, arch)
        @views incident = reshape(direct[1,:], 1, :)
        for p in axes(dτ,2)
            @views dlayer.ap_J̇₀⁻[rows,1,:,p] .=
                -layer.j₀⁻[rows,1,:] .* reshape(dτ[:,p], 1, :) ./ qp.μ₀
        end
        @views dlayer.ap_J̇₀⁻[rows,1,:,iparam] .= T(2) .* qp.μ₀ .* incident
    end
    return CoreRT.synchronize_if_gpu()
end

function chunk_layout(params, linear, ib)
    ng = size(linear.τ̇_abs[1], 1)
    layout = CoreRT.ParameterLayout(aerosol_params=7, n_aerosols=3, n_gases=ng, n_surface=1)
    key = CoreRT.ParameterKey
    keys = [key(:atmosphere, :surface_pressure)]
    native = [CoreRT.psurf_index(layout)]
    destinations = [1]
    for i in 1:3
        a = CoreRT.aerosol_range(layout, i)
        append!(keys, (key(:aerosol, :tau_ref; component=i), key(:aerosol, :z0; component=i)))
        append!(native, (a[1], a[6]))
        append!(destinations, (AOD[i], Z0[i]))
    end
    gas = findfirst(==("CO2"), params.absorption_params.variable_molecules[1])
    if gas !== nothing
        for iz in 1:19
            push!(keys, key(:gas, :vmr; component="CO2", layer=iz))
            push!(native, CoreRT.gas_layer_index(layout, gas+1, iz, 19))
            push!(destinations, CO2[iz])
        end
    end
    nlayer = length(keys)
    surf = (nlayer+1):(nlayer+1)
    push!(keys, key(:surface, :albedo; band=ib))
    push!(destinations, first(surface_cols(ib)))
    sif = (nlayer+2):(nlayer+(ib == 1 ? 3 : 1))
    if ib == 1
        push!(keys, key(:source, :A757; band=1), key(:source, :gamma; band=1))
        append!(destinations, (AMP, GAM))
    end
    names = STATE_NAMES[destinations]
    return CoreRT.ActiveParameterLayout(keys, names, keys, names, native, nlayer;
                                        surface_columns=surf, sif_columns=sif), destinations
end

function trial_from_state(setup, reference, x)
    aod_on = first(s.aod760 for s in setup.input.states if s.aerosol_case != "none")
    aod550 = ntuple(i -> exp(x[AOD[i]]) * AOD550_ON[i] / aod_on[i], 3)
    return ElasticTrial(reference, x[1], FT.(x[CO2] .* 1e-6), aod550,
        Tuple(x[Z0]), ntuple(i -> Tuple(x[surface_cols(i)]), 3), x[AMP], x[GAM])
end

function chunk_jacobian(setup, trial, ib, ν)
    band = setup.grids[ib]
    anchor = RRSXCO2Common.surface_basis_grids(FT)[ib]
    p = RRSXCO2Common.load_parameters(; float_type=FT, architecture=:GPU, nstreams=AEROSOL_NSTREAMS)
    set_common!(p, trial)
    select_band!(p, ib, ν, band_surface(trial.coeff[ib], anchor, ν))
    model, linear = model_from_parameters(LinMode(), p; external_solar=true,
        aerosol_anchor_bands=[band], vertical_grid=CoreRT.FixedAltitudeGrid(),
        compute_aerosol_microphysics_jacobians=false, compute_h2o_jacobians=false)
    layout, destinations = chunk_layout(p, linear, ib)
    CoreRT._require_complete_abundance_tangents(
        CoreRT._abundance_contract(linear), 1, collect(
            CoreRT._native_layer_selection(layout, 3, size(linear.τ̇_abs[1],1)).gas_columns), 19)
    sources = if ib == 1
        F0, _ = source_set(ν, false, setup.solar_T)
        SolarBeam(F₀=F0) + Round1SIF(collect(ν), trial.sif_amplitude, trial.sif_gamma)
    else
        elastic_sources(ν, trial, ib, setup.solar_T)
    end
    result = CoreRT.rt_run(noRS{FT}(), model, linear, 3, size(linear.τ̇_abs[1],1), 1, 1;
                           sources, active_layout=layout)
    stokes = Array(result.toa)[1,:,:]
    raw = Array(result.toa_jacobian)[1,:,:,:]
    out = zeros(Float64, 3, length(ν), STATE_COUNT)
    ξ = Float64.(2 .* (ν .- first(anchor)) ./ (last(anchor) - first(anchor)) .- 1)
    for (local_i, j) in enumerate(destinations)
        column = @view raw[:,:,local_i]
        if j == first(surface_cols(ib))
            for (k, φ) in zip(surface_cols(ib), (ones(length(ν)), ξ, (3 .* ξ.^2 .- 1) ./ 2))
                out[:,:,k] .= column .* reshape(φ, 1, :)
            end
        else
            factor = j in CO2 ? 1e-6 :
                     j in AOD ? trial.aod550[j-first(AOD)+1] :
                     j in Z0 ? exp(trial.log_z0_km[j-first(Z0)+1]) : 1.0
            out[:,:,j] .= factor .* column
        end
    end
    return stokes, out
end

function with_jacobian(setup, trial)
    parts = Vector{Vector{Float64}}()
    jacobians = Matrix{Float64}[]
    for (ib, spec) in enumerate(BAND_SPECS)
        band = setup.grids[ib]
        width = ib == 1 ? O2_WIDTH : CO2_WIDTH
        stos = zeros(FT, 3, length(band))
        dsto = zeros(Float64, 3, length(band), STATE_COUNT)
        for lo in 1:width:length(band)
            k = lo:min(lo+width-1, length(band))
            stos[:,k], dsto[:,k,:] = chunk_jacobian(setup, trial, ib, band[k])
        end
        wave = RRSXCO2Common.wavelengths_nm(Float64.(band))
        coeff = setup.coefficients[spec.name]
        push!(parts, detector(band, stos, coeff, spec))
        push!(jacobians, process_stokes_jacobian(wave, dsto, coeff, spec))
    end
    ends = cumsum(length.(parts))
    ranges = [(i==1 ? 1 : ends[i-1]+1):ends[i] for i in eachindex(ends)]
    return ForwardEvaluation(vcat(parts...), vcat(jacobians...), ranges)
end

function digest(f)
    return bytes2hex(open(sha256, f))
end

function scene_inputs(setup, idx)
    reference = setup.input.states[idx]
    aod_path = joinpath(ROUND1_OUT, "round1_retrieval_aod_priors.json")
    co2_path = joinpath(ROUND1_OUT, "round1_retrieval_co2_prior.json")
    aod, co2 = map(f -> JSON3.read(read(f)), (aod_path, co2_path))
    (aod.scene_plan_sha256 == co2.scene_plan_sha256 == setup.input.plan_sha) ||
        error("inconsistent AOD, CO2 and truth-plan hashes")
    aod.aerosol_free_aod_prior_fraction_of_aerosol_on == 0.001 ||
        error("wrong clear-sky AOD prior")
    xa = zeros(STATE_COUNT)
    σ = zeros(STATE_COUNT)
    xa[1], σ[1] = 1000, 4
    xa[CO2] = Float64.(co2.layer_prior_mean_vmr) .* 1e6
    a = aod.aerosol_cases[Symbol(reference.aerosol_case)]
    xa[AOD] .= [a.log_aod760_prior_mean[s] for s in SPECIES]
    σ[AOD] .= sqrt.([aod.log_aod760_prior_variance[s] for s in SPECIES])
    xa[Z0] .= (0.6480, 0.5679, log(12.120602005))
    σ[Z0] .= sqrt.((0.5760, 0.5760, 7.84e-8))
    for ib in 1:3
        j = first(surface_cols(ib))
        xa[j] = reference.coeff[ib][1]
        σ[j:j+2] .= (0.10*xa[j], 0.05, 0.05)
    end
    xa[AMP], xa[GAM] = reference.sif_amplitude, SIF_GAMMA
    σ[AMP], σ[GAM] = 0.3, 7e-6
    Sa = diagm(σ.^2)
    Sa[CO2,CO2] .= reduce(hcat, co2.layer_covariance_vmr2)' .* 1e12
    cholesky(Symmetric(Sa))

    obs = joinpath(ROUND1_OUT, "observations_round1", reference.scene_id * "_observations.nc")
    data = NCDataset(obs, "r") do ds
        ds.attrib["observation_complete"] == 1 &&
            ds.attrib["scene_plan_sha256"] == setup.input.plan_sha &&
            ds.attrib["scene_id"] == reference.scene_id || error("invalid paired observations")
        (; uncorr=Float64.(ds["measurement_uncorrected"][:,:]),
           corr=Float64.(ds["measurement_corrected"][:,:]), var=Float64.(ds["Se_diagonal"][:]))
    end
    return (; reference, xa, Sa, data, obs_sha256=digest(obs),
             aod_prior_sha256=digest(aod_path), co2_prior_sha256=digest(co2_path))
end

end # module ACOSGridRound1Retrieval
