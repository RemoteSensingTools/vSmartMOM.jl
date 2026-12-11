using LinearAlgebra, Test
include("ACOSRound1p4.jl")
const W = ACOSRound1p4
const L = W.Archive

relerr(a,b) = norm(a-b) / max(norm(a), eps())

@testset "Round 1.4 dispersion and instrument" begin
    nominal = collect(758.:0.015:771.995)
    d = [0.005,-0.004,0.003]
    @test W.warped(nominal,zeros(3)) == nominal
    abc = W.original_coefficients(d)
    @test maximum(abs, W.warped(nominal,d) - evalpoly.(nominal,Ref(abc))) < 1e-12
    @test_throws W.OutsideDomain W.warped(nominal,[0.,-8.,0.])
    @test_throws W.OutsideDomain W.check_albedo([0.95,0.0,-0.2]) # interior maximum
    @test_throws W.OutsideDomain W.check_albedo([-0.001,0.0,0.0])
    ν = collect(12936.6:0.1:13210)
    analyzer = [0.5,-0.48,0.155,0]
    op = W.Detector(ν,analyzer)
    λ = 1e7 ./ ν
    signal = (3 .- exp.(-((λ .- 763.4)./0.021).^2)) ./ (1e7 ./ λ.^2)
    δ = [signal'; 0.02signal'; 0.04signal']
    y = W.convolve(op, reshape(W.scalar(op,δ),:,1), nominal)
    ref = W.Instrument.process_stokes_spectrum(λ,δ,analyzer,W.Instrument.band_spec(:o2a))
    @test maximum(abs, y.y[:,1]-ref) < 5e-14
    @test_throws W.OutsideDomain W.check_support(op,nominal .+ 1)
    for j in 1:3
        ds = 1e-5 .* (1:3 .== j)
        f(s) = vec(W.convolve(op,reshape(W.scalar(op,δ),:,1),W.warped(nominal,s)).y)
        @test relerr(y.dy[:,1] .* W.dispersion_basis(nominal)[:,j], (f(ds)-f(-ds))/2e-5) < 2e-4
    end
end

@testset "Round 1.4 LUT albedo derivative at knots" begin
    ν = collect(12936.6:0.1:13210)
    ρ = [0.,0.25,0.5,0.75,1.]
    stencil = (; nu=ν, rho=ρ, delta=[a^2+s*ν[i]*1e-5 for a in ρ,s in 1:3,i in eachindex(ν)])
    c = W.Correction(stencil,extrema(ν),[0.5,0.3,0.15])
    p = [0.5,0.,0.]
    @test W.native_correction(c,p).jac[:,:,1] ≈ fill(1.25,3,length(ν))
    p[1] = 1.0
    @test W.native_correction(c,p).jac[:,:,1] ≈ fill(1.75,3,length(ν))
end

if !isempty(ARGS)
    @testset "Signed Round 1.3 closure and real six-column sensitivities" begin
        release = L.open_release(first(ARGS))
        L.read_audit(release)
        stencil = L.lut_stencil(release.m.lut_file)
        for scene in ("acos19_001","acos19_018")
            case = L.stored_scene(release,scene)
            t = case.inputs
            λ = case.wave[case.band .== 1]
            c = W.Correction(stencil,t.basis,t.analyzer)
            p = t.p[:,11]
            @test c.ν == t.nu
            @test maximum(abs,W.native_correction(c,p).s-t.delta[:,:,11]) < 5e-13
            frozen = W.corrected_band(c,p,λ)
            @test maximum(abs,frozen.y-case.d[case.band .== 1,11]) < 2e-11
            d = [0.005,-0.004,0.003] # diagnostic warp, not an orbit-derived injection
            centers = W.warped(λ,d)
            live = W.corrected_band(c,p,centers)
            NCDatasets = L.NCDatasets
            ray = NCDatasets.NCDataset(joinpath(release.root,scene*".nc"),"r") do ds
                op = W.Detector(ds["wavenumber_o2a"][:],t.analyzer)
                sp = reshape(W.scalar(op,ds["stokes_rayleigh_o2a"][:,:]),:,1)
                x -> W.convolve(op,sp,x)
            end
            @test maximum(abs,(ray(λ).y[:,1] + frozen.y) - case.d[case.band .== 1,11] - ray(λ).y[:,1]) < 2e-11
            for j in 1:3
                shift = 1e-7 .* (1:3 .== j)
                fd = (W.corrected_band(c,p+shift,centers).y - W.corrected_band(c,p-shift,centers).y)/2e-7
                @test relerr(live.dp[:,j],fd) < 5e-4
                change = 2e-6 .* (1:3 .== j)
                f(x) = ray(x).y[:,1] + W.corrected_band(c,p,x).y
                fd = (f(W.warped(λ,d+change)) - f(W.warped(λ,d-change)))/4e-6
                @test relerr((live.dλ + ray(centers).dy[:,1]) .* W.dispersion_basis(λ)[:,j],fd) < 5e-4
            end
        end
    end
end

if length(ARGS) == 2
    @testset "Production blinded observation loader, both pilot scenes" begin
        release = L.open_release(ARGS[1])
        dir = ARGS[2]
        manifest = L.JSON3.read(read(joinpath(dir,"manifest.json")))
        for scene in ("acos19_001","acos19_018")
            path = joinpath(release.root,"observations_round1",scene*"_observations.nc")
            base = L.NCDataset(path,"r") do ds
                (; uncorr=Float64.(ds["measurement_uncorrected"][:,:]),var=Float64.(ds["Se_diagonal"][:]))
            end
            case = W.blinded_case(dir,manifest,release,scene,L.digest(path),base)
            @test length(case.nominal) == 934
            @test size(case.y) == (2742,11)
            @test case.y[935:end,:] == base.uncorr[935:end,:]
            @test !haskey(case,:d_nm)
        end
    end
end
