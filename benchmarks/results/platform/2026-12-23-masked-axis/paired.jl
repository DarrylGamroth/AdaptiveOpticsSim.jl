# Select the v0.4.22 masked axis only between fully joined exposures.
# Run from the adaptive-optics-simulations repository root.
include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))
const reference = Ref(false)

function WFS._pyramid_masked_axis!(dest::Matrix{ComplexF32}, src, mask, columns)
    if !reference[]
        return invoke(WFS._pyramid_masked_axis!, Tuple{Any,Any,Any,Any}, dest, src, mask, columns)
    end
    (; active, tiles) = columns
    (; tile, forward, backward) = tiles
    n, width = size(tile)
    @inbounds for offset in 0:width:(n - 1)
        fill!(tile, zero(eltype(tile)))
        for y in first(active):8:last(active), k in 1:2:width
            @simd for j in y:min(y + 7, last(active))
                tile[j, k] = src[offset + k, j]
                tile[j, k + 1] = src[offset + k + 1, j]
            end
        end
        B.execute_fft_plan!(tile, forward)
        @simd for i in eachindex(tile)
            tile[i] *= mask[offset * n + i]
        end
        B.execute_fft_plan!(tile, backward)
        # This batch has consumed every input it overwrites when dest === src.
        # Write eight consecutive x frequencies per row of the 8 × 8 block.
        for y in 1:8:n, k in 1:8:width, j in y:(y + 7)
            Base.Cartesian.@nexprs 8 i -> dest[offset + k + i - 1, j] = tile[j, k + i - 1]
        end
    end
    return dest
end

function exposure!(trial, i, old)
    reference[] = old
    return sample!(trial, i)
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
        exposure!(a, i, true)
        exposure!(b, i, false)
    end
    @assert !any(id.name in ("CUDA", "AMDGPU") for id in keys(Base.loaded_modules))
    GC.gc()
    for j in 1:pairs
        i = j + 12
        if isodd(j)
            at, aa = exposure!(a, i, true)
            bt, ba = exposure!(b, i, false)
        else
            bt, ba = exposure!(b, i, false)
            at, aa = exposure!(a, i, true)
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
            @assert a.stage.workers.planes isa WFS._PyramidTileBatch
            @assert b.stage.workers.planes isa WFS._PyramidTileBatch
            @info "Paired replay" label before=length(a.stage.workers.helpers)+1 after=length(b.stage.workers.helpers)+1
            compare!(io, label, a, b, plant == "starlite" ? 48 : 80)
            GC.gc()
        end
    end
end

paired(ARGS)
