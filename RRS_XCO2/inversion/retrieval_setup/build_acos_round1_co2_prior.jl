#!/usr/bin/env julia

using JSON3, LinearAlgebra, NCDatasets, SHA

const PRIOR_PATH = "/RetrievalResults/apriori_covariance_matrix"
const PRESSURE_PATH = "/RetrievalResults/vector_pressure_levels_apriori"
const NAMES_PATH = "/RetrievedStateVector/state_vector_names"

function raw_slice(source, dataset, start, count, dir)
    bin = tempname(dir)
    run(pipeline(`h5dump -d $dataset -s $start -c $count -b LE -o $bin $source`;
                 stdout=devnull))
    return read(bin)
end

function mapped_co2_prior(source, sounding, truth_plan, scene_path)
    raw_plan = read(truth_plan)
    plan = JSON3.read(raw_plan)
    sigma = Float64.(plan.pressure_interface_fractions)
    length(sigma) == 20 || error("expected 20 ACOS interfaces")
    plan_sha = bytes2hex(sha256(raw_plan))
    layer_weights = NCDataset(scene_path, "r") do ds
        ds.attrib["simulation_complete"] == 1 || error("scene is not complete")
        ds.attrib["scene_plan_sha256"] == plan_sha || error("truth plan hash mismatch")
        ds["pressure_interface"][:] == Float32.(plan.surface_pressure_hpa .* sigma) ||
            error("saved atmosphere differs from the approved ACOS grid")
        Float64.(ds["dry_air_weight"][:])
    end
    length(layer_weights) == 19 && all(>(0), layer_weights) ||
        error("invalid dry-air weights")

    meta = read(`h5dump -d $NAMES_PATH -s $(string(sounding,",0")) -c 1,20 $source`, String)
    actual = [parse(Int, m[1]) for m in eachmatch(r"\"CO2 VMR for Press Lvl ([0-9]+)\"", meta)]
    actual == collect(1:20) || error("source CO2 levels are not the expected first 20 states")
    raw_cov, raw_p = mktempdir() do dir
        raw_slice(source, PRIOR_PATH, "$sounding,0,0", "1,20,20", dir),
        raw_slice(source, PRESSURE_PATH, "$sounding,0", "1,20", dir)
    end
    length(raw_cov) == 8*20*20 && length(raw_p) == 8*20 ||
        error("expected Float64 native ACOS data")
    native_p = collect(reinterpret(Float64, raw_p))
    isapprox(native_p ./ native_p[end], sigma; rtol=2e-7, atol=2e-9) ||
        error("native sounding is not on the adopted ACOS sigma grid")
    source_cov = reshape(collect(reinterpret(Float64, raw_cov)), 20, 20)
    isapprox(source_cov, source_cov'; rtol=1e-12, atol=0) ||
        error("native covariance is not symmetric")
    native = Symmetric((source_cov + source_cov') ./ 2)
    cholesky(native)

    # Within each adopted layer q is constant and VMR is linear in pressure
    # between the two ACOS interfaces. The dry-air-weighted mean is their
    # arithmetic mean; absolute dry-air column weights still differ by layer.
    M = zeros(19, 20)
    for i in 1:19
        M[i,i:i+1] .= 0.5
    end
    mapped = M * native * M'
    covariance = Symmetric((mapped + mapped') ./ 2)
    cholesky(covariance) # No ridge, taper, eigenvalue truncation, or fixed layer.
    values = eigvals(covariance)
    numerical_rank = rank(covariance)
    numerical_rank == 19 || error("mapped prior rank $numerical_rank/19")
    xco2_sigma_ppm = 1e6 * sqrt(dot(layer_weights, covariance * layer_weights))
    return (;
        schema="rrs-xco2-acos-grid-round1-co2-prior-v1",
        scene_plan_sha256=plan_sha, pressure_interface_fractions=sigma,
        native_covariance=(file=abspath(source), dataset=PRIOR_PATH,
                           sounding_zero_based=sounding, block_sha256=bytes2hex(sha256(raw_cov))),
        dry_air_weights_source=abspath(scene_path), dry_air_weights=layer_weights,
        mapping=[collect(M[i,:]) for i in axes(M, 1)],
        layer_covariance_vmr2=[collect(covariance[i,:]) for i in axes(covariance, 1)],
        layer_prior_mean_vmr=fill(plan.co2_background_and_prior_ppm * 1e-6, 19),
        eigenvalues_vmr2=values, numerical_rank, xco2_sigma_ppm)
end

function main(args)
    length(args) == 5 || error("usage: SOURCE_H5 SOUNDING_ZERO_BASED TRUTH_PLAN TRUTH_NC OUTPUT")
    source, row, truth, scene_path, output = args
    !ispath(output) || error("refusing to replace $output")
    prior = mapped_co2_prior(source, parse(Int, row), truth, scene_path)
    open(output, "w") do io
        JSON3.pretty(io, prior)
        println(io)
    end
    @info "Mapped CO2 prior" prior.numerical_rank prior.xco2_sigma_ppm output
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main(ARGS)
