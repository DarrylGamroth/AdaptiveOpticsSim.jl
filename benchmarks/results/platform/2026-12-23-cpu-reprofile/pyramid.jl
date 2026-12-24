# Restore the original per-point intensity planes during preparation of
# the reference graph. Both graphs then run the production dispatches.
include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))
const reference = Ref(false)

@eval WFS function _prepare_pyramid_workers(front_end, input::Union{PupilFunction,ElectricField}, ws)
    if !Main.reference[]
        return invoke(_prepare_pyramid_workers, Tuple{Any,Any,Any}, front_end, input, ws)
    end
    policy = _pyramid_workers[]
    points = modulation_point_count(front_end.modulation)
    storage = _pyramid_point_storage(ws)
    field = storage.focal_field
    tile = storage.column_fft.tiles.tile
    bytes = sizeof(ws.intensity) + sizeof(field) + sizeof(tile)
    count = min(points, policy.count, Threads.nthreads(:default), 1 + policy.bytes ÷ bytes)
    n = input.metadata.dimensions[1]
    buffers = map(1:(count - 1)) do _
        scratch = _pyramid_point_storage(field, front_end.propagation.plan, n, (n, 0),
            ws.pyramid_mask; reuse_spectrum=true)
        PyramidRateWorkspace(scratch, ws.pyramid_mask, ws.phasor, similar(ws.intensity),
            NoPyramidModulationBatchWorkspace(), true)
    end
    images = map(ws -> ws.intensity, buffers)
    planes = FixedSizeVectorDefault{eltype(images)}(images)
    helpers = map(buffers) do local_ws
        _pyramid_worker(_PyramidJob(local_ws, front_end, input, planes, 0))
    end
    return (; points, planes, helpers=FixedSizeVectorDefault{eltype(helpers)}(helpers))
end

function simulation(plant, workers)
    builders = (gpi2=() -> lockstep("benchmarks/pyramid-workers/gpi2.yaml",
            :pyramid, :photon_rate),
        copper=() -> lockstep("revolt-copper/scenario.yaml", :pwfs, :pwfs_photon_rate),
        starlite=starlite)
    return B.with_measured_ffts() do
        WFS.with_pyramid_workers(getproperty(builders, Symbol(plant)), workers)
    end
end

function compare!(io, label, a, b, pairs)
    for i in 1:12
        sample!(a, i)
        sample!(b, i)
    end
    @assert !any(id.name in ("CUDA", "AMDGPU") for id in keys(Base.loaded_modules))
    GC.gc()
    for j in 1:pairs
        i = j + 12
        if isodd(j)
            at, aa = sample!(a, i)
            bt, ba = sample!(b, i)
        else
            bt, ba = sample!(b, i)
            at, aa = sample!(a, i)
        end
        @assert aa == ba == 0
        @assert all(isequal(x, y) for (x, y) in zip(a.products, b.products))
        @assert isequal(a.stage.workspace.intensity, b.stage.workspace.intensity)
        println(io, join((label, j, at, bt, aa, ba), ','))
    end
    flush(io)
end

function paired(args)
    output, wisdom = args[1:2]
    @assert Threads.nthreads(:default) == 8
    @assert !haskey(ENV, "AOS_SIMULATION_HOST")
    B.configure_fftw_threading!(:native)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    open(output, "w") do io
        println(io, "plant,pair,base_ms,variant_ms,base_bytes,variant_bytes")
        for label in args[3:end]
            plant = first(split(label, '-'))
            count = endswith(label, "-six") ? 6 : 8
            B.FFTW.forget_wisdom()
            B.FFTW.import_wisdom(joinpath(wisdom, plant * ".wisdom"))
            reference[] = true
            a = simulation(plant, count)
            reference[] = false
            b = simulation(plant, count)
            @assert a.stage.workers.planes isa AbstractVector
            @assert b.stage.workers.planes isa WFS._PyramidTileBatch
            @info "Paired replay" label before=length(a.stage.workers.helpers)+1 after=length(b.stage.workers.helpers)+1
            compare!(io, label, a, b, plant == "starlite" ? 32 : 80)
            GC.gc()
        end
    end
end

paired(ARGS)
