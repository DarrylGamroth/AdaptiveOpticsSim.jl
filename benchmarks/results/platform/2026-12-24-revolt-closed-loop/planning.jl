# Serial control for the Copper frame-140 mismatch. Use a dedicated process.
include(joinpath(@__DIR__, "../../../../examples/integrations/multirate/instruments/benchmark.jl"))

function direct(spec, saved; export_file=nothing)
    FFTW.forget_wisdom()
    isnothing(saved) || FFTW.import_wisdom(saved)
    plant = load_plant(spec)
    loop = prepare_loop(plant.graph, spec, plant.port, false)
    isnothing(export_file) || FFTW.export_wisdom(export_file)
    trace = map(1:FRAMES) do i
        record = exposure!(loop, i)
        products = (; atmosphere=graph_output(plant.graph, :atmosphere_opd),
            mirror=graph_output(plant.graph, :pdm_surface_opd), pupil=record.pupil,
            rate=graph_output(plant.graph, :pwfs_photon_rate), record.raw,
            record.command, record.feedback)
        map(copy, products)
    end
    println("peak command in nm ", 1e9 * maximum(x -> maximum(abs, x.command), trace))
    flush(stdout)
    return trace
end

function compare_trace(truth, other)
    for k in keys(first(truth))
        i = findfirst(i -> truth[i][k] != other[i][k], eachindex(truth))
        isnothing(i) && continue
        a = Float64.(truth[i][k])
        b = Float64.(other[i][k])
        println(k, " first difference frame ", i, " changed ", count(a .!= b),
            " max ", maximum(abs, a .- b), " relative ", norm(a .- b) / norm(a))
    end
    println("all products equal ", truth == other)
    flush(stdout)
    return any(i -> truth[i].command != other[i].command, eachindex(truth))
end

function diagnose(root)
    Backends.configure_fftw_threading!(:native)
    FFTW.set_num_threads(1)
    BLAS.set_num_threads(1)
    name, digest = only(filter(pair -> first(pair) == "revolt-copper", CASES))
    spec = inputs_for(abspath(root, name), digest)
    mktempdir() do directory
        cached = joinpath(directory, "first.fftw")
        truth = direct(spec, nothing; export_file=cached)
        for j in 1:2
            println("fresh ", j)
            compare_trace(truth, direct(spec, nothing)) && break
        end
        println("restored")
        compare_trace(truth, direct(spec, cached))
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && diagnose(only(ARGS))
