# CPU integration check for check_external_optics.py. Reference products come
# from the upstream camera, constructed separately from the cold compiler.
using AdaptiveOpticsSim
using AdaptiveOpticsSim: AlgorithmGraphs, Optics
using FFTW, FITSIO, LinearAlgebra, Proper, SHA, Statistics, Test, YAML

function reference_array(root, scenario, key)
    name = scenario[key]
    path = realpath(joinpath(root, name))
    basename(name) == name && dirname(path) == root || error("invalid reference path")
    bytes2hex(open(sha256, path)) == scenario[key * "_sha256"] ||
        error("reference hash differs for $name")
    return FITS(path, "r") do file
        permutedims(read(file[1]), (2, 1))
    end
end

function benchmark_products(owner, mode, T, setup, samples)
    step! = Optics.propagate_compiled_optical_paths!
    step!(owner)
    allocated = @allocated step!(owner)
    elapsed = [1e3 * @elapsed(step!(owner)) for _ in 1:samples]
    println((; mode, T, setup_s=setup, samples, median_ms=median(elapsed),
        p95_ms=quantile(elapsed, 0.95), heap_bytes=allocated,
        retained_bytes=Base.summarysize(owner), peak_rss_bytes=Int(Sys.maxrss())))
end

function check_products(root, metadata, reader, scenarios, ::Type{T}, samples) where {T}
    live = metadata["live"]
    dm = zeros(T, live["dm_size"], live["dm_size"])
    opd = zeros(T, live["entrance_size"], live["entrance_size"])
    attenuation = similar(opd)
    fill!(attenuation, 0)
    setup = @elapsed owner = Optics.prepare_compiled_optical_paths(metadata, reader;
        T, dm_opd=dm, entrance_opd=opd, entrance_attenuation=attenuation)
    tolerance = T === Float32 ? 5e-4 : 2e-8
    mode = metadata["mode"]
    @testset "$mode $T" begin
        seen = Matrix{T}[]
        for scenario in scenarios
            label = scenario["label"]
            load_product(key) = reference_array(root, scenario, key)
            input = load_product("dm_opd")
            @test size(input) == size(dm)
            copyto!(dm, input)
            @test iszero(dm) == (label == "zero")
            if label == "asymmetric_entrance"
                copyto!(opd, load_product("entrance_opd"))
                copyto!(attenuation, load_product("entrance_attenuation"))
                @test !iszero(opd) && !iszero(attenuation)
            else
                fill!(opd, 0)
                fill!(attenuation, 0)
            end
            products = Optics.propagate_compiled_optical_paths!(owner)
            for name in (:fringed, :unfringed, :reference)
                expected = load_product(String(name))
                actual = getproperty(products, name)
                relative = norm(actual - expected) / norm(expected)
                println("$mode $T $label $name relative_error=$relative")
                @test isfinite(relative) && relative < tolerance
            end
            @test all(image -> image != products.fringed, seen)
            push!(seen, copy(products.fringed))
        end
    end
    # Last scenario has the Fourier command, plus the live pupil on sky.
    benchmark_products(owner, mode, T, setup, samples)
    return nothing
end

function main(directory, mode, samples)
    realpath(pkgdir(AdaptiveOpticsSim)) == realpath(joinpath(@__DIR__, "..")) ||
        error("Julia project must use this AdaptiveOpticsSim checkout")
    BLAS.set_num_threads(1)
    FFTW.set_num_threads(1)
    println("Julia $VERSION, Proper $(pkgversion(Proper)), FFTW.jl $(pkgversion(FFTW))")
    root = realpath(directory)
    metadata, reader = AlgorithmGraphs._read_compiled_optical_model(joinpath(root, "model.yaml"))
    scenarios = YAML.load_file(joinpath(root, "references.yaml"))
    labels = ["zero", "poke_first", "poke_middle", "poke_last", "asymmetric_fourier"]
    mode == "sky" && push!(labels, "asymmetric_entrance")
    @test [entry["label"] for entry in scenarios] == labels
    @test metadata["mode"] == mode
    @test metadata["configuration"] == "reference" && metadata["dm_base"] == "fitted"
    @test metadata["preset"] == "medium" && metadata["ghosts"]
    @test metadata["provenance"]["fitted_pixel_mtf"]
    for T in (Float64, Float32)
        check_products(root, metadata, reader, scenarios, T, samples)
        GC.gc()
    end
end

main(ARGS[1], ARGS[2], parse(Int, ARGS[3]))
