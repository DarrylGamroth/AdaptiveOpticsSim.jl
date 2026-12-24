# Run from the adaptive-optics-simulations root using AOS 0.4.23.
include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))
using Random

const F = B.FFTW
const batch_width = 32
const reference = Ref(true)

# Benchmark-only FFTW.jl internals. Both arguments are disposable during
# planning. Transform y with stride 1 on input and n on output, batching
# across x with the opposite strides. Keep FFTW.jl's ownership and checks.
function direct_plan(x::StridedMatrix{ComplexF32}, y::StridedMatrix{ComplexF32}, flags)
    Base.require_one_based_indexing(x, y)
    n, width = size(x)
    @assert F.fftw_provider == "fftw" && Sys.WORD_SIZE == 64
    @assert strides(x) == (1, n) && !Base.mightalias(x, y)
    @assert size(y) == (width, n) && strides(y) == (1, n)
    dims = Int[n, 1, n]
    batch = Int[width, n, 1]
    return F.@exclusive begin
        plan = ccall((:fftwf_plan_guru64_dft, F.libfftw3f), F.PlanPtr,
            (Cint, Ptr{Int}, Cint, Ptr{Int}, Ptr{ComplexF32}, Ptr{ComplexF32}, Cint, UInt32),
            1, dims, 1, batch, x, y, F.BACKWARD, flags)
        plan == C_NULL && error("FFTW did not produce a direct inverse")
        F.cFFTWPlan{ComplexF32,F.BACKWARD,false,2}(plan, flags, (1,), x, y)
    end
end

function WFS._pyramid_axis_tiles(field::Matrix{ComplexF32}, mask::Transpose)
    tiles = invoke(WFS._pyramid_axis_tiles, Tuple{Any,Transpose}, field, mask)
    n, width = size(tiles.tile)
    @assert iszero(width % batch_width) && iszero(n % width)
    # Use the same search effort on every geometry.
    flags = F.DESTROY_INPUT | F.PATIENT
    first_batch = 1:batch_width
    plan = direct_plan(view(tiles.tile, :, first_batch), view(similar(field), first_batch, :), flags)
    return (; tiles..., plan)
end

function WFS._pyramid_masked_axis!(dest::Matrix{ComplexF32}, src, mask, columns)
    if reference[]
        return invoke(WFS._pyramid_masked_axis!, Tuple{Any,Any,Any,Any}, dest, src, mask, columns)
    end
    (; active, tiles) = columns
    (; tile, forward, plan) = tiles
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
        for start in 1:batch_width:width
            block = start:(start + batch_width - 1)
            mul!(view(dest, offset .+ block, :), plan, view(tile, :, block))
        end
    end
    return dest
end

# Also check the alternative that leaves both FFTs in the physical layout.
function strided!(dest, src, logical_mask, active, width, forward, backward)
    n = size(dest, 1)
    dest === src || (dest[:, active] .= view(src, :, active))
    fill!(view(dest, :, 1:(first(active) - 1)), 0)
    fill!(view(dest, :, (last(active) + 1):n), 0)
    for offset in 0:width:(n - 1)
        rows = (offset + 1):(offset + width)
        slab = view(dest, rows, :)
        mul!(slab, forward, slab)
        @inbounds for j in 1:n
            @simd for i in rows
                dest[i, j] *= logical_mask[i, j]
            end
        end
        mul!(slab, backward, slab)
    end
    return dest
end

function check_axis()
    rng = Xoshiro(942)
    active = 138:370
    reference[] = false
    for n in (512, 544, 2048)
        field = zeros(ComplexF32, n, n)
        randn!(rng, view(field, :, active))
        mask = cis.(randn(rng, Float32, n, n))
        storage = permutedims(mask)
        expected = n .* F.ifft(F.fft(ComplexF64.(field), (2,)) .* mask, (2,))
        tiles = WFS._pyramid_axis_tiles(field, transpose(storage))
        width = size(tiles.tile, 2)
        slab = view(similar(field), 1:width, :)
        forward = F.plan_fft!(slab, (2,); flags=F.MEASURE)
        backward = F.plan_bfft!(slab, (2,); flags=F.MEASURE)
        for reuse in (false, true), direct in (false, true)
            src = fill(ComplexF32(NaN), n, n)
            src[:, active] .= view(field, :, active)
            dest = reuse ? src : fill(ComplexF32(NaN), n, n)
            fill!(tiles.tile, ComplexF32(NaN))
            if direct
                WFS._pyramid_masked_axis!(dest, src, storage, (; active, tiles))
            else
                strided!(dest, src, mask, active, width, forward, backward)
            end
            relative = norm(dest - expected) / norm(expected)
            @info "Complex field check" n reuse direct relative
            @assert relative < 3e-6
        end
    end
end

function simulation(plant)
    builders = (gpi2=() -> lockstep("benchmarks/pyramid-workers/gpi2.yaml",
            :pyramid, :photon_rate),
        copper=() -> lockstep("revolt-copper/scenario.yaml", :pwfs, :pwfs_photon_rate),
        starlite=starlite)
    return B.with_measured_ffts() do
        WFS.with_pyramid_workers(getproperty(builders, Symbol(plant)), 8)
    end
end

function exposure!(case, i, baseline)
    reference[] = baseline
    return sample!(case, i)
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
        pixels, rate, opd = a.products
        pixels2, rate2, opd2 = b.products
        @assert opd == opd2
        intensity = a.stage.workspace.intensity
        rel_native = norm(intensity - b.stage.workspace.intensity) / norm(intensity)
        @assert rel_native < 3e-6
        rel = norm(rate - rate2) / norm(rate)
        flux = abs(sum(Float64, rate2) / sum(Float64, rate) - 1)
        delta = maximum(abs.(Float64.(pixels) .- Float64.(pixels2)))
        changed = count(pixels .!= pixels2)
        @assert rel < 3e-6 && flux < 3e-6 && isfinite(delta)
        println(io, join((label, j, at, bt, aa, ba, rel_native, rel, flux, delta, changed), ','))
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
    check_axis()
    open(output, "w") do io
        println(io, "plant,pair,base_ms,variant_ms,base_bytes,variant_bytes," *
            "rel_native,rel_rate,rel_flux,max_pixel,changed")
        for label in args[3:end]
            B.FFTW.forget_wisdom()
            B.FFTW.import_wisdom(joinpath(wisdom, label * ".wisdom"))
            reference[] = true
            a = simulation(label)
            reference[] = false
            b = simulation(label)
            for case in (a, b)
                @assert case.stage.workers.planes isa WFS._PyramidTileBatch
                @assert length(case.stage.workers.helpers) == 7
            end
            @info "Prepared paired replay" label
            compare!(io, label, a, b, label == "starlite" ? 32 : 80)
            GC.gc()
        end
    end
end

paired(ARGS)
