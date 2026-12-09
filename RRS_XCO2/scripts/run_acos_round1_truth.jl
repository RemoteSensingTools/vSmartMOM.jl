#!/usr/bin/env julia

# Reuse the canonical optical/geometry settings without invoking the legacy runner.
include(joinpath(@__DIR__, "generate_truth_map.jl"))
include(joinpath(@__DIR__, "..", "inversion", "instrument", "SyntheticOCO2.jl"))
using .SyntheticOCO2
using JSON3, SHA

const PLAN = get(ENV, "ROUND1_SCENE_PLAN",
    joinpath(homedir(), "data", "XCO2_RRS_sensitivity", "new", "round1_scene_plan.json"))
const ROUND1_OUT = get(ENV, "ROUND1_OUT",
    joinpath(homedir(), "data", "XCO2_RRS_sensitivity", "new"))
const ANALYZER = get(ENV, "ROUND1_ANALYZER", joinpath(homedir(), "code", "github",
    "uni_vSmartMOM", "RRS_XCO2", "inversion", "instrument", "representative_stokes_coefficients.nc"))
const O2_WIDTH = parse(Int, get(ENV, "O2_CHUNK_POINTS", "256"))
const CO2_WIDTH = parse(Int, get(ENV, "CO2_CHUNK_POINTS", "2048"))
const AOD550_ON = (0.3665052845, 0.0824636890, 0.0091626321)
const SPECIES = (:sulfate, :organic_carbon, :utls_sulfate)
const BANDS = (:o2a, :weak_co2, :strong_co2)
const PREF = 1000.0
const SIF_NU_REF = 1.0e7 / 757
const SIF_GAMMA = 0.0018

struct Round1State
    index::Int
    scene_id::String
    surface::String
    aerosol_case::String
    xco2_ppm::Float64
    aod550::NTuple{3,Float64}
    aod760::NTuple{3,Float64}
    sif_amplitude::Float64
    coeff::NTuple{3,NTuple{3,Float64}}
end

function round1_input()
    raw = read(PLAN)
    plan = JSON3.read(raw)
    @assert plan.schema == "rrs-xco2-acos-grid-round1-plan-v1"
    @assert plan.pressure_interface_fractions == [1e-4; collect(1:19) ./ 19]
    @assert plan.surface_pressure_hpa == PREF && plan.sif_gamma == SIF_GAMMA
    @assert plan.sif_reference_nm == 757 && length(plan.scenes) == 80
    @assert plan.co2_background_and_prior_ppm == 400 &&
        plan.co2_exponential_scale_height_km == plan.co2_anomaly_top_agl_km == 10
    @assert bytes2hex(sha256(read(joinpath(ROOT, "truth_map", "scene_components.dat")))) ==
        plan.scene_catalog_sha256
    states = map(enumerate(plan.scenes)) do (i, row)
        @assert row.scene_id == @sprintf("acos19_%03d", i)
        @assert row.true_sif_amplitude_757_mw_m2_sr_nm in (0, 0.5)
        coeffs = plan.surface_legendre_coefficients[Symbol(row.surface)]
        aod760 = ntuple(j -> Float64(row.true_aod760[SPECIES[j]]), 3)
        aod550 = sum(aod760) == 0 ? (0.0, 0.0, 0.0) : AOD550_ON
        Round1State(i, row.scene_id, row.surface, row.aerosol_case, row.true_xco2_ppm,
            aod550, aod760, row.true_sif_amplitude_757_mw_m2_sr_nm,
            ntuple(j -> Tuple(Float64.(coeffs[BANDS[j]])), 3))
    end
    return (; states, plan_sha=bytes2hex(sha256(raw)))
end

# Remap piecewise-isothermal source layers. q conserves dry and wet mass;
# T conserves each target layer's hydrostatic thickness.
molar_mass(q) = inv((1-q)/0.0289644 + q/0.01801534)
function acos_profile(params)
    p = [0.1; Float64.(params.p[1:end-1]); PREF]
    T = Float64.([first(params.T); params.T])
    q = Float64.([first(params.q); params.q])
    @assert length(p) == length(T)+1 == length(q)+1 && issorted(p)
    H = 8.3144598 .* T ./ (1000 * 9.8032465 .* molar_mass.(q))
    z = [reverse(cumsum(reverse(H .* log.(p[2:end] ./ p[1:end-1])))); 0.0]
    edges = PREF .* [1e-4; collect(1:19) ./ 19]
    new_T, new_q, basis = zeros(19), zeros(19), zeros(19)
    for k in 1:19
        dz = 0.0
        dry = 0.0
        for j in eachindex(T)
            lo, hi = max(edges[k], p[j]), min(edges[k+1], p[j+1])
            hi > lo || continue
            new_q[k] += (hi-lo)*q[j]
            dry += (hi-lo)*(1-q[j])
            dz += H[j]*log(hi/lo)
            # p is exponential in z within each source layer. Integrate the
            # shifted CO2 exponential analytically only below 10 km ASL.
            z_hi = z[j+1] + H[j]*log(p[j+1]/hi)
            z_hi < 10 || continue
            z_lo = z[j+1] + H[j]*log(p[j+1]/lo)
            cut_lo = z_lo > 10 ? hi*exp((z_hi-10)/H[j]) : lo
            z_cut = min(z_lo, 10)
            int_exp = (hi*exp(-z_hi/10) - cut_lo*exp(-z_cut/10))/(1+H[j]/10)
            basis[k] += (1-q[j])*(int_exp-exp(-1)*(hi-cut_lo))
        end
        new_q[k] /= edges[k+1]-edges[k]
        new_T[k] = dz * 1000 * 9.8032465 * molar_mass(new_q[k]) /
            (8.3144598 * log(edges[k+1]/edges[k]))
        basis[k] /= dry
    end
    @assert isapprox(sum(diff(edges) .* new_q), sum(diff(p) .* q); rtol=1e-12)
    return (; p=FT.(edges), T=FT.(new_T), q=FT.(new_q), basis)
end

const PROFILE = Ref{Any}(nothing)
function decoded_profile(data, target)
    _, _, _, w, _, _, dz = CoreRT.compute_atmos_profile_fields(data.T, data.p,
        data.q, Dict{String,FT}())
    weights = Float64.(w)
    weights ./= sum(weights)
    scale = (target-400)/sum(weights .* data.basis)
    vmr = FT.((400 .+ scale .* data.basis) .* 1e-6)
    realised = 1e6 * sum(weights .* vmr)
    @assert abs(realised-target) < 1e-4
    return (; vmr, weights, realised, z=[reverse(cumsum(reverse(Float64.(dz) ./ 1000))); 0.0])
end

function prepare_truth_co2_profile!(params, state::Round1State)
    data = PROFILE[]
    co2 = decoded_profile(data, state.xco2_ppm)
    params.p = copy(data.p)
    params.T = copy(data.T)
    params.q = copy(data.q)
    params.profile_reduction_n = -1
    params.absorption_params.vmr["CO2"] = co2.vmr
    return params
end

function check_model_column(model, state)
    @assert model.profile.p_half == PROFILE[].p
    c = Float64.(model.profile.vmr["CO2"])
    w = Float64.(model.profile.vcd_dry)
    @assert abs(1e6 * sum(c .* w)/sum(w) - state.xco2_ppm) < 1e-4
end

sif_radiance_wavenumber(nu, a) =
    (757^2/1e7)*a*(SIF_NU_REF/nu)*(1+SIF_GAMMA*(nu-SIF_NU_REF))

function round1_sources(nu, amplitude, solar_T)
    F0, _ = source_set(nu, false, solar_T)
    L = sif_radiance_wavenumber.(Float64.(nu), amplitude)
    all(>=(0), L) || error("SIF is negative on this extended Raman grid")
    sif_flux = zeros(FT, 3, length(nu))
    sif_flux[1, :] .= FT.(pi .* L)
    return F0, SolarBeam(F₀=F0) + SurfaceSIF(SIF₀=sif_flux)
end

function verify_surface_source(state)
    @assert sum(state.aod760) == 0
    nu = FT.(SIF_NU_REF .+ [-0.1, 0.0, 0.1])
    model = build_o2(state, output_grids()[1], nu)
    fill!(model.τ_abs[1], 0)
    fill!(model.τ_rayl[1], 0)
    F0 = zeros(FT, 3, length(nu))
    sif_flux = copy(F0)
    L = FT.(sif_radiance_wavenumber.(Float64.(nu), 0.5))
    sif_flux[1, :] .= FT(pi) .* L
    src = SolarBeam(F₀=F0) + SurfaceSIF(SIF₀=sif_flux)
    stokes = toa3(CoreRT.rt_run_toa(model; i_band=1, sources=src))
    @assert isapprox(stokes[1,:], L; rtol=2e-5, atol=1e-8)
    @assert maximum(abs, stokes[2:3,:]) < 1e-8
    @info "Transparent-atmosphere SIF radiance verified" central_Lnu=stokes[1,2]
end

function verify_surface_storage(state, band, solar_T)
    # This small diagnostic grid is not part of any output spectrum.
    nu = band[800:1300]
    model = build_o2(state, band, nu)
    F0, src = round1_sources(nu, state.sif_amplitude, solar_T)
    flag = CoreRT._SHARE_LAMBERTIAN_RRS_SURFACE_ZEROS
    was = flag[]
    function solve(share)
        flag[] = share
        r = CoreRT.rt_run_toa(make_rrs(model,F0), model; i_band=1, sources=src)
        return (toa3(r.elastic), toa3(r.inelastic))
    end
    try
        baseline = solve(false)
        CUDA.synchronize(); GC.gc(); CUDA.reclaim()
        shared = solve(true)
        @assert all(isfinite, baseline[1]) && all(isfinite, baseline[2])
        @assert all(isapprox.(baseline, shared; rtol=1e-6, atol=1e-7))
        @info "Shared zero-buffer equivalence verified" elastic_max_error=maximum(abs, baseline[1] - shared[1]) inelastic_max_error=maximum(abs, baseline[2] - shared[2])
    finally
        flag[] = was
    end
    return nothing
end

function round1_o2(state, band, solar_T)
    result = (rayleigh=zeros(FT, 3, length(band)), cabannes=zeros(FT, 3, length(band)),
              rrs=zeros(FT, 3, length(band)))
    for lo in 1:O2_WIDTH:length(band)
        hi = min(lo + O2_WIDTH - 1, length(band))
        core = band[lo:hi]
        solve, keep = o2_solve_grid(core)
        @assert solve[keep] == core
        @info "O2 Raman chunk" state=state.scene_id lo hi nsolve=length(solve)
        model = build_o2(state, band, solve)
        check_model_column(model, state)
        F0, src = round1_sources(solve, state.sif_amplitude, solar_T)
        rr = CoreRT.rt_run_toa(make_rrs(model,F0), model; i_band=1, sources=src)
        result.cabannes[:,lo:hi] = toa3(rr.elastic, keep)
        result.rrs[:,lo:hi] = toa3(rr.inelastic, keep)
        rr = model = src = F0 = nothing
        CUDA.synchronize(); GC.gc(); CUDA.reclaim()
        rm = build_o2(state, band, core)
        _, rs = round1_sources(core, state.sif_amplitude, solar_T)
        result.rayleigh[:,lo:hi] = toa3(CoreRT.rt_run_toa(rm; i_band=1, sources=rs))
        rm = rs = nothing
        CUDA.synchronize(); GC.gc(); CUDA.reclaim()
    end
    return result
end

function round1_co2(state, iband, band, solar_T)
    result = zeros(FT, 3, length(band))
    for lo in 1:CO2_WIDTH:length(band)
        hi = min(lo + CO2_WIDTH - 1, length(band))
        nu = band[lo:hi]
        @info "CO2 chunk" state=state.scene_id iband lo hi
        model = build_co2(state, iband, band, nu)
        check_model_column(model, state)
        _, src = round1_sources(nu, 0.0, solar_T)
        result[:,lo:hi] = toa3(CoreRT.rt_run_toa(model; i_band=1, sources=src))
        model = src = nothing
        CUDA.synchronize(); GC.gc(); CUDA.reclaim()
    end
    return result
end

detector(band, stokes, coeff, spec) = process_stokes_spectrum(
    RRSXCO2Common.wavelengths_nm(Float64.(band)), Float64.(stokes), coeff, spec)

function write_scene(path, state, input, revision, grids, optics, detector_out, coeff)
    temp = path * ".tmp." * string(getpid())
    data = PROFILE[]
    profile = decoded_profile(data, state.xco2_ppm)
    NCDataset(temp, "c") do ds
        for (name, unit, values) in (
            ("pressure_interface", "hPa", data.p), ("altitude_interface", "km", profile.z),
            ("temperature", "K", data.T), ("specific_humidity", "kg kg-1", data.q),
            ("co2_vmr", "mol mol-1", profile.vmr), ("dry_air_weight", "1", profile.weights))
            dim = name in ("pressure_interface", "altitude_interface") ? "interface" : "layer"
            haskey(ds.dim, dim) || defDim(ds, dim, length(values))
            defVar(ds, name, values, (dim,); attrib=Dict("units"=>unit))
        end
        defDim(ds, "stokes", 3)
        defDim(ds, "analyzer_coefficient", 4)
        for (k, spec) in enumerate(BAND_SPECS)
            band = String(spec.name)
            hires_dim = band * "_hires"
            sample_dim = band * "_sample"
            samples = synthetic_grid(spec)
            defDim(ds, hires_dim, length(grids[k]))
            defDim(ds, sample_dim, length(samples))
            defVar(ds, "wavenumber_" * band, grids[k], (hires_dim,);
                attrib=Dict("units"=>"cm-1"))
            defVar(ds, "wavelength_" * band, samples, (sample_dim,);
                attrib=Dict("units"=>"nm"))
            defVar(ds, "analyzer_" * band, coeff[spec.name], ("analyzer_coefficient",))
            for (name, array) in pairs(optics[k])
                defVar(ds, "stokes_" * string(name) * "_" * band, array, ("stokes", hires_dim);
                    attrib=Dict("units"=>"mW m-2 sr-1 (cm-1)-1"))
            end
            for (name, array) in pairs(detector_out[k])
                defVar(ds, string(name) * "_" * band, array, (sample_dim,);
                    attrib=Dict("units"=>"mW m-2 sr-1 nm-1"))
            end
        end
        RRSXCO2Common.write_absco_provenance!(ds.attrib)
        RRSXCO2Common.write_fourier_convergence_provenance!(ds.attrib)
        ds.attrib["profile_preparation"] = "ACOS B11 sigma interfaces; conserved humidity mass and hydrostatic heights"
        ds.attrib["scene_id"] = state.scene_id
        ds.attrib["surface"] = state.surface
        ds.attrib["aerosol_case"] = state.aerosol_case
        ds.attrib["xco2_target_ppm"] = state.xco2_ppm
        ds.attrib["xco2_realised_ppm"] = profile.realised
        ds.attrib["aod760_by_species"] = collect(state.aod760)
        ds.attrib["aerosol_species_order"] = join(string.(SPECIES), ",")
        ds.attrib["aod550_by_species"] = collect(state.aod550)
        ds.attrib["sif_reference_wavelength_nm"] = 757.0
        ds.attrib["sif_757_mW_m-2_sr-1_nm-1"] = state.sif_amplitude
        ds.attrib["sif_hemispheric_flux_757_mW_m-2_nm-1"] = pi*state.sif_amplitude
        ds.attrib["sif_gamma"] = SIF_GAMMA
        ds.attrib["sza_deg"] = SZA_DEG
        ds.attrib["vza_deg"] = VZA_DEG
        ds.attrib["relative_azimuth_deg"] = RELATIVE_AZIMUTH_DEG
        ds.attrib["raman_shoulder_cm-1"] = SHOULDER_CM
        ds.attrib["o2_chunk_points"] = O2_WIDTH
        ds.attrib["oco_operator"] = "M11*I - M12*Q + M13*U; per-nm; Gaussian ILS +/-6 sigma; no normalization"
        ds.attrib["measurement_noise"] = "none"
        ds.attrib["source_revision"] = revision
        ds.attrib["scene_plan_sha256"] = input.plan_sha
        ds.attrib["simulation_complete"] = Int32(1)
    end
    mv(temp, path; force=false)
end

function main_round1()
    input = round1_input()
    params = load_parameters(; float_type=FT, architecture=:GPU, nstreams=AEROSOL_NSTREAMS)
    PROFILE[] = acos_profile(params)
    for target in (395,397.5,400,402.5,405)
        p = decoded_profile(PROFILE[], target)
        @info "Validated column" target p.realised layers=length(p.vmr)
    end
    get(ENV, "ROUND1_PREFLIGHT", "0") == "1" && return
    @assert SZA_DEG == FT(30) && iszero(VZA_DEG) && iszero(RELATIVE_AZIMUTH_DEG)
    @assert O2_WIDTH > 0 && CO2_WIDTH > 0
    CUDA.functional() || error("CUDA unavailable")
    CUDA.device!(DEVICE)
    @info "Round 1 device" device=CUDA.device() host=gethostname()
    expected = abspath(joinpath(@__DIR__, "..", ".."))
    @assert realpath(pkgdir(vSmartMOM)) == realpath(expected)
    revision = readchomp(Cmd(["git","-C",expected,"rev-parse","HEAD"]))
    mkpath(ROUND1_OUT)
    args = isempty(ARGS) ? collect(1:80) : parse.(Int, ARGS)
    @assert length(unique(args)) == length(args)
    grids = output_grids()
    solar_T = solar_interpolator()
    coeff = read_representative_coefficients(ANALYZER)
    get(ENV, "ROUND1_CHECK_SIF", "0") == "1" && verify_surface_source(input.states[1])
    get(ENV, "ROUND1_CHECK_STORAGE", "0") == "1" &&
        verify_surface_storage(input.states[18], grids[1], solar_T)
    o2_cache = Dict()
    co2_cache = Dict()
    for id in args
        s = input.states[id]
        path = joinpath(ROUND1_OUT, s.scene_id * ".nc")
        if isfile(path)
            NCDataset(path) do ds
                @assert ds.attrib["simulation_complete"] == 1 &&
                    ds.attrib["scene_plan_sha256"] == input.plan_sha &&
                    ds.attrib["source_revision"] == revision &&
                    ds.attrib["o2_chunk_points"] == O2_WIDTH &&
                    ds.attrib["scene_id"] == s.scene_id
            end
            @info "Already complete" scene=s.scene_id
            continue
        end
        @info "Round 1 scene" scene=s.scene_id surface=s.surface aerosol=s.aerosol_case sif=s.sif_amplitude
        o2 = get!(o2_cache, (s.surface,s.aerosol_case,s.sif_amplitude)) do
            round1_o2(s, grids[1], solar_T)
        end
        co2 = map((2,3)) do k
            get!(co2_cache, (s.surface,s.aerosol_case,s.xco2_ppm,k)) do
                round1_co2(s, k, grids[k], solar_T)
            end
        end
        optics = (o2, (rayleigh=co2[1],), (rayleigh=co2[2],))
        detector_out = map(1:3) do k
            spec = BAND_SPECS[k]
            f(a) = detector(grids[k], a, coeff[spec.name], spec)
            ray = f(optics[k].rayleigh)
            @assert all(isfinite, ray) && minimum(ray) >= 0
            if k != 1
                return (radiance_truth=ray, radiance_rayleigh=ray,
                        radiance_corrected=ray, delta_y=zeros(length(ray)))
            end
            cab, rrs = f(o2.cabannes), f(o2.rrs)
            truth = f(Float64.(o2.cabannes) .+ Float64.(o2.rrs))
            @assert all(isfinite, truth) && minimum(truth) >= 0
            @assert isapprox(truth, cab .+ rrs; rtol=1e-12, atol=1e-12)
            delta = cab .+ rrs .- ray
            corrected = truth .- delta
            @assert isapprox(corrected, ray; rtol=1e-12, atol=1e-12)
            return (radiance_truth=truth, radiance_rayleigh=ray,
                radiance_corrected=corrected, delta_y=delta, radiance_cabannes=cab, radiance_rrs=rrs)
        end
        write_scene(path, s, input, revision, grids, optics, detector_out, coeff)
        @info "Published Round 1 scene" scene=s.scene_id path
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main_round1()
