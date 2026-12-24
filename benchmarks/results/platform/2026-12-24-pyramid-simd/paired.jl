# Run from the adaptive-optics-simulations root. Select the implementation
# only after all workers from the previous exposure have joined.
include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))
using Test
const reference = Ref(true)

@inline function original_scatter!(dest, tile, offset, ::Val{Rows}) where {Rows}
    n, width = size(tile)
    @inbounds for y in 1:Rows:n
        # Tiled grids are multiples of 32. Keep the short loop fixed length.
        stop = Rows == 8 ? y + 7 : min(y + Rows - 1, n)
        for k in 1:8:width, j in y:stop
            Base.Cartesian.@nexprs 8 i -> dest[offset + k + i - 1, j] = tile[j, k + i - 1]
        end
    end
    return dest
end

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
        if sizeof(tile) >= 1024^2
            original_scatter!(dest, tile, offset, Val(48))
        else
            original_scatter!(dest, tile, offset, Val(8))
        end
    end
    return dest
end

function prepare(label, cache_dir)
    builders = (gpi2=() -> lockstep("benchmarks/pyramid-workers/gpi2.yaml",
            :pyramid, :photon_rate),
        copper=() -> lockstep("revolt-copper/scenario.yaml", :pwfs, :pwfs_photon_rate),
        starlite=starlite)
    return B.with_measured_ffts() do
        WFS.with_pyramid_tuning(getproperty(builders, Symbol(label)); max_workers=8, cache_dir)
    end
end

function exposure!(trial, i, old)
    reference[] = old
    return sample!(trial, i)
end

function compare!(io, label, a, b, pairs)
    for i in 1:16
        exposure!(a, i, isodd(i))
        exposure!(b, i, iseven(i))
    end
    GC.gc()
    for j in 1:pairs
        i = j + 16
        # Balance execution order and which simulation owns the reference buffers.
        base, variant = mod(j, 4) < 2 ? (a, b) : (b, a)
        if isodd(j)
            at, aa = exposure!(base, i, true)
            bt, ba = exposure!(variant, i, false)
        else
            bt, ba = exposure!(variant, i, false)
            at, aa = exposure!(base, i, true)
        end
        @assert aa == ba == 0
        @assert all(isequal(x, y) for (x, y) in zip(a.products, b.products))
        @assert isequal(a.stage.workspace.intensity, b.stage.workspace.intensity)
        println(io, join((label, j, at, bt, aa, ba), ','))
    end
    flush(io)
end

function paired(args)
    output, directory = args[1:2]
    mkpath(directory)
    @assert Threads.nthreads(:default) == 8
    B.configure_fftw_threading!(:native)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    open(output, "w") do io
        println(io, "plant,pair,base_ms,variant_ms,base_bytes,variant_bytes")
        for label in args[3:end]
            B.FFTW.forget_wisdom()
            path = joinpath(directory, label * ".wisdom")
            cache = joinpath(directory, label)
            isfile(path) && B.FFTW.import_wisdom(path)
            reference[] = true
            records, a = Test.collect_test_logs(() -> prepare(label, cache))
            logs, b = Test.collect_test_logs(() -> prepare(label, cache))
            choice(r) = only(filter(e -> e.message == "CPU Pyramid modulation", r)).kwargs
            x, y = choice(records), choice(logs)
            @assert y[:cache_hit] && x[:selected] == y[:selected]
            @assert x[:final_width] == y[:final_width] && x[:fft_threads] == y[:fft_threads] == 1
            @assert a.stage.workers.planes isa WFS._PyramidTileBatch
            @assert b.stage.workers.planes isa WFS._PyramidTileBatch
            @assert !any(id.name in ("CUDA", "AMDGPU") for id in keys(Base.loaded_modules))
            @info "Replay" label workers=x[:selected] width=x[:final_width]
            isfile(path) || B.FFTW.export_wisdom(path)
            compare!(io, label, a, b, label == "starlite" ? 100 : 200)
            GC.gc()
        end
    end
end

paired(ARGS)
