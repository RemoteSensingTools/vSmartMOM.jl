module ACOSRound1p4

using LinearAlgebra
using NCDatasets
include("ACOSRound1LUTRelease.jl")
const Archive = ACOSRound1LUTRelease
const Instrument = Archive.SyntheticOCO2
const CENTER_NM = 765.0
const HALFSPAN_NM = 7.0
const DISPERSION_NAMES = ("o2a_offset_nm", "o2a_stretch_nm", "o2a_curvature_nm")

function blinded_case(dir, manifest, release, scene, obs_sha256, baseline)
    row = only(filter(r -> r.scene == scene, manifest.scenes))
    path = joinpath(dir,scene*".nc")
    Archive.same(row.file == basename(path) && Archive.digest(path) == row.sha256 &&
        row.original_obs_sha256 == obs_sha256 == release.originals[scene].observations.sha256,
        "blinded measurement checksum mismatch")
    return NCDataset(path,"r") do ds
        Archive.check_metadata(ds.attrib,(; scene_id=scene, observation_schema=manifest.schema,
                                          original_obs_sha256=obs_sha256, observation_complete=1))
        expected = Set(("wavelength_nominal_nm","band_index","member_index","random_seed_uint64",
                        "Se_diagonal","measurement"))
        Archive.same(Set(keys(ds)) == expected && ds["member_index"][:] == collect(Archive.MEMBERS),
                     "unexpected data in blind payload")
        λ = Float64.(ds["wavelength_nominal_nm"][:])
        band = Int.(ds["band_index"][:])
        ranges = [UnitRange(extrema(findall(==(i),band))...) for i in 1:3]
        y = Float64.(ds["measurement"][:,:])
        var = Float64.(ds["Se_diagonal"][:])
        # BandSpec is nominally typed; use the same module for specs and grid construction.
        nominal = reduce(vcat,Instrument.synthetic_grid.(Instrument.BAND_SPECS))
        Archive.same(λ == nominal && reduce(vcat,collect.(ranges)) == collect(eachindex(λ)) &&
            all(i -> all(==(i), band[ranges[i]]),1:3) &&
            size(y)==size(baseline.uncorr) && all(isfinite,y) && var==baseline.var &&
            y[last(ranges[1])+1:end,:]==baseline.uncorr[last(ranges[1])+1:end,:],
            "blinded observations changed detector, variances or CO2-band measurements")
        (; y,var,ranges,nominal=λ[ranges[1]],sha256=row.sha256)
    end
end

struct OutsideDomain <: Exception
    reason::String
end
Base.showerror(io::IO, e::OutsideDomain) = print(io, e.reason)

function dispersion_basis(λ)
    u = (Float64.(λ) .- CENTER_NM) ./ HALFSPAN_NM
    return hcat(ones(length(u)), u, u.^2)
end

original_coefficients(d) = (d[1] - CENTER_NM*d[2]/HALFSPAN_NM + (CENTER_NM/HALFSPAN_NM)^2*d[3],
    1 + d[2]/HALFSPAN_NM - 2*CENTER_NM*d[3]/HALFSPAN_NM^2, d[3]/HALFSPAN_NM^2)

function warped(λ, d)
    all(isfinite, d) && length(d) == 3 || throw(OutsideDomain("invalid dispersion coefficients"))
    limits = (Float64.(extrema(λ)) .- CENTER_NM) ./ HALFSPAN_NM
    all(u -> 1 + (d[2] + 2d[3]*u)/HALFSPAN_NM > 0, limits) ||
        throw(OutsideDomain("nonmonotone wavelength mapping"))
    return Float64.(λ) + dispersion_basis(λ)*collect(d)
end

"""Fixed physical wavelength grid, Stokes analyzer and normalized synthetic slit."""
struct Detector
    wavelength_nm::Vector{Float64}
    order::Vector{Int}
    density_weights::Matrix{Float64}
    quadrature::Vector{Float64}
    width_nm::Float64
end

function Detector(ν, analyzer, spec=Instrument.band_spec(:o2a))
    λ = 1e7 ./ Float64.(ν)
    order = sortperm(λ)
    λ = λ[order]
    dx = diff(λ)
    all(>(0), dx) && all(isfinite, λ) || error("invalid native spectral grid")
    weights = (analyzer[1:3] .* [1,-1,1]) * transpose(1e7 ./ λ.^2)
    q = [dx[1]/2; (dx[1:end-1] + dx[2:end])/2; dx[end]/2]
    return Detector(λ, order, weights, q, Instrument.fwhm_to_sigma(spec.fwhm_nm))
end

function scalar(op::Detector, stokes::AbstractMatrix)
    size(stokes) == size(op.density_weights) || throw(DimensionMismatch("Stokes layout"))
    return vec(sum(stokes[:,op.order] .* op.density_weights; dims=1))
end

function check_support(op::Detector, centers)
    λ, width = op.wavelength_nm, op.width_nm
    first(λ) <= minimum(centers)-6width && maximum(centers)+6width <= last(λ) ||
        throw(OutsideDomain("incomplete six-sigma slit support"))
end

"""Convolve columns and differentiate their normalized Gaussian integrals in the center."""
function convolve(op::Detector, spectra::AbstractMatrix, centers)
    λ, width = op.wavelength_nm, op.width_nm
    size(spectra,1) == length(λ) || throw(DimensionMismatch("spectral layout"))
    check_support(op, centers)
    y = zeros(Float64, length(centers), size(spectra,2))
    dy = similar(y)
    for (j, center) in enumerate(centers)
        i = searchsortedfirst(λ, center-6width):searchsortedlast(λ, center+6width)
        local_offset = λ[i] .- center
        w = op.quadrature[i] .* exp.(-0.5 .* (local_offset ./ width).^2)
        w ./= sum(w)
        dw = w .* (local_offset .- dot(w, local_offset)) ./ width^2
        for k in axes(spectra, 2)
            profile = @view spectra[i,k]
            y[j,k] = dot(w, profile)
            dy[j,k] = dot(dw, profile)
        end
    end
    return (; y, dy)
end

struct Correction
    ν::Vector{Float64}
    ρ::Vector{Float64}
    Δ::Array{Float64,3}  # albedo, Stokes, wavenumber
    basis::Matrix{Float64}
    op::Detector
end

function Correction(stencil, limits, analyzer)
    lo, hi = Float64.(limits)
    i = findall(n -> lo <= n <= hi, stencil.nu)
    ν = stencil.nu[i]
    t = 2 .* (ν .- lo) ./ (hi-lo) .- 1
    basis = hcat(ones(length(ν)), t, (3 .* t.^2 .- 1)./2)
    return Correction(ν, stencil.rho, stencil.delta[:,:,i], basis, Detector(ν, analyzer))
end

"""Check the whole polynomial on the fixed native band, including interior extrema."""
function check_albedo(p, lo=0.0, hi=1.0)
    all(isfinite, p) || throw(OutsideDomain("nonfinite A-band albedo"))
    nodes = [-1.0, 1.0]
    if !iszero(p[3]) && abs(p[2]/(3p[3])) < 1
        push!(nodes, -p[2]/(3p[3]))
    end
    all(t -> lo <= Archive.poly(p,t) <= hi, nodes) ||
        throw(OutsideDomain("A-band albedo outside the LUT domain; no clipping"))
end

function native_correction(c::Correction, p)
    check_albedo(p, first(c.ρ), last(c.ρ))
    alb = c.basis*collect(p)
    s = zeros(3, length(alb))
    jac = zeros(3, length(alb), 3)
    for (i,a) in enumerate(alb)
        # Choose the right derivative at interior knots; use the left at max.
        k = min(searchsortedlast(c.ρ,a), length(c.ρ)-1)
        first(c.ρ) <= a <= last(c.ρ) || throw(OutsideDomain("native albedo outside LUT"))
        dρ = c.ρ[k+1]-c.ρ[k]
        for st in 1:3
            base = c.Δ[k,st,i]
            slope = (c.Δ[k+1,st,i]-base)/dρ
            s[st,i] = base + (a-c.ρ[k])*slope
            for j in 1:3
                jac[st,i,j] = slope*c.basis[i,j]
            end
        end
    end
    return (; s, jac)
end

function corrected_band(c::Correction, p, centers)
    s = native_correction(c,p)
    columns = hcat(scalar(c.op,s.s), (scalar(c.op,view(s.jac,:,:,j)) for j in 1:3)...)
    r = convolve(c.op,columns,centers)
    return (; y=r.y[:,1], dλ=r.dy[:,1], dp=r.y[:,2:4])
end

end # module
