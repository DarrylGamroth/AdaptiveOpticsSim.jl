include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))

function run_profiles(args)
    dir, wisdom, conf = args[1:3]
    @assert Threads.nthreads(:default) == 8
    @assert !haskey(ENV, "AOS_SIMULATION_HOST")
    mkdir(dir)
    mkpath(wisdom)
    B.configure_fftw_threading!(:native)
    BLAS.set_num_threads(1)
    builders = (gpi2=() -> lockstep("benchmarks/pyramid-workers/gpi2.yaml",
            :pyramid, :photon_rate),
        copper=() -> lockstep("revolt-copper/scenario.yaml", :pwfs, :pwfs_photon_rate),
        starlite=starlite, spiders=() -> spiders(conf))
    labels = length(args) == 3 ? string.(keys(builders)) : args[4:end]
    open(joinpath(dir, "runs.csv"), "w") do io
        println(io, "plant,workers,run,steps,median_ms,p95_ms,max_ms,max_bytes,sha256")
        for label in labels
            @info "Preparing CPU simulation" label
            path = joinpath(wisdom, label * ".wisdom")
            B.FFTW.forget_wisdom()
            B.set_fft_provider_threads!(label == "spiders" ? 8 : 1)
            isfile(path) && B.FFTW.import_wisdom(path)
            case = B.with_measured_ffts() do
                WFS.with_pyramid_workers(getproperty(builders, Symbol(label)), 8)
            end
            isfile(path) || B.FFTW.export_wisdom(path)
            @assert !any(id.name in ("CUDA", "AMDGPU") for id in keys(Base.loaded_modules))
            measure(io, label, case, dir; max_step_bytes=0,
                profile=!haskey(ENV, "SKIP_PROFILE"))
            GC.gc()
        end
    end
end
run_profiles(ARGS)
