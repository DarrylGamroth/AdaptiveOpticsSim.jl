# Run from the adaptive-optics-simulations root in two fresh Julia processes.
include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))
using Test

function simulation(label, cache_dir, fixed)
    builders = (gpi2=() -> lockstep("benchmarks/pyramid-workers/gpi2.yaml",
            :pyramid, :photon_rate),
        copper=() -> lockstep("revolt-copper/scenario.yaml", :pwfs, :pwfs_photon_rate),
        starlite=starlite)
    build = getproperty(builders, Symbol(label))
    return B.with_measured_ffts() do
        if isnothing(fixed)
            WFS.with_pyramid_tuning(build; max_workers=8, cache_dir)
        else
            WFS.with_pyramid_workers(build, fixed)
        end
    end
end

function compare!(io, label, baseline, tuned, samples)
    for i in 1:16
        sample!(baseline, i)
        sample!(tuned, i)
    end
    GC.gc()
    for j in 1:samples
        i = j + 16
        if isodd(j)
            a, aa = sample!(baseline, i)
            b, ba = sample!(tuned, i)
        else
            b, ba = sample!(tuned, i)
            a, aa = sample!(baseline, i)
        end
        @assert aa == ba == 0
        pixels, rate, opd = baseline.products
        pixels2, rate2, opd2 = tuned.products
        @assert isequal(opd, opd2)
        @assert isequal(baseline.stage.workspace.intensity, tuned.stage.workspace.intensity)
        @assert isequal(rate, rate2) && isequal(pixels, pixels2)
        println(io, join((label, j, a, b, aa, ba), ','))
    end
    flush(io)
end

# Separate stage preparation from compilation of the simulation and
# from time spent building the rest of the graph. Reuse measured wisdom.
function measure_setup(label, stage, cache_dir)
    function prepare(dir)
        Test.collect_test_logs() do
            B.with_measured_ffts() do
                WFS.with_pyramid_tuning(; max_workers=8, cache_dir=dir) do
                    WFS.prepare_wfs_optics(stage.front_end, stage.input, stage.output)
                end
            end
        end
    end
    function measure(dir, hit)
        GC.gc()
        elapsed = @timed prepare(dir)
        logs, _ = elapsed.value
        decision = only(filter(r -> r.message == "CPU Pyramid modulation", logs)).kwargs
        @assert decision[:cache_hit] == hit
        return elapsed.time
    end
    # Exercise the hit first so compilation of the wrapper is excluded.
    prepare(cache_dir)
    miss_s = mktempdir(dir -> measure(dir, false))
    hit_s = median([measure(cache_dir, true) for _ in 1:3])
    @info "Stage preparation" label miss_s hit_s
end

function run_case!(io, label, directory, hit)
    B.FFTW.forget_wisdom()
    path = joinpath(directory, label * ".wisdom")
    cache_dir = joinpath(directory, label)
    hit && B.FFTW.import_wisdom(path)
    setup = @timed Test.collect_test_logs() do
        simulation(label, cache_dir, nothing)
    end
    logs, tuned = setup.value
    choice = only(filter(r -> r.message == "CPU Pyramid modulation", logs)).kwargs
    @assert choice[:cache_hit] == hit
    widths = filter(r -> r.message == "CPU Pyramid final inverse", logs)
    @assert length(widths) == (hit ? 0 : 1)
    selected, width = choice[:selected], choice[:final_width]
    @assert choice[:fft_threads] == 1
    baseline = simulation(label, nothing, selected)
    hit || B.FFTW.export_wisdom(path)
    @assert !any(id.name in ("CUDA", "AMDGPU") for id in keys(Base.loaded_modules))
    @info "Complete build including compilation" label hit seconds=setup.time selected width
    hit || @info "Width trials" label results=only(widths).kwargs
    compare!(io, label, baseline, tuned, label == "starlite" ? 60 : 120)
    if hit && get(ENV, "MEASURE_SETUP", "0") == "1"
        measure_setup(label, tuned.stage, cache_dir)
    end
end

function paired_width(args)
    output, directory, mode = args[1:3]
    @assert mode in ("miss", "hit") && Threads.nthreads(:default) == 8
    mkpath(directory)
    B.configure_fftw_threading!(:native)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    open(output, "w") do io
        println(io, "plant,pair,base_ms,variant_ms,base_bytes,variant_bytes")
        for label in args[4:end]
            run_case!(io, label, directory, mode == "hit")
            GC.gc()
        end
    end
end

paired_width(ARGS)
