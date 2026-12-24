# Standalone experiment. Run from the simulations checkout. Override dispatch
# only in this process, and change the selector only between joined exposures.
include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))
const reference = Ref(false)

function WFS._pyramid_detect_tiles!(out::Matrix{Float32}, field, tiles, reuse, initialize)
    if !reference[]
        return invoke(WFS._pyramid_detect_tiles!, Tuple{Any,Any,Any,Any,Any},
            out, field, tiles, reuse, initialize)
    end
    # In-place final inverse from 9a0ef96a.
    (; backward, scale) = tiles
    n = size(field, 1)
    width = WFS._PYRAMID_TILE_WIDTH
    for first_column in 1:width:n
        block = view(field, :, first_column:(first_column + width - 1))
        B.execute_fft_plan!(block, backward)
        offset = (first_column - 1) * n
        @inbounds @simd for i in eachindex(block)
            value = scale * block[i]
            reuse || (block[i] = value)
            intensity = abs2(value)
            out[offset + i] = initialize ? intensity : out[offset + i] + intensity
        end
    end
    return out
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
        rel = norm(rate - rate2) / norm(rate)
        flux = abs(sum(Float64, rate2) / sum(Float64, rate) - 1)
        delta = maximum(abs.(Float64.(pixels) .- Float64.(pixels2)))
        changed = count(pixels .!= pixels2)
        @assert rel < 3e-6 && flux < 3e-6 && isfinite(delta)
        println(io, join((label, j, at, bt, aa, ba, rel, flux, delta, changed), ','))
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
        println(io, "plant,pair,base_ms,variant_ms,base_bytes,variant_bytes," *
            "rel_rate,rel_flux,max_pixel,changed")
        for label in args[3:end]
            B.FFTW.forget_wisdom()
            B.FFTW.import_wisdom(joinpath(wisdom, label * ".wisdom"))
            reference[] = true
            a = simulation(label)
            reference[] = false
            b = simulation(label)
            @info "Prepared paired replay" label
            compare!(io, label, a, b, label == "starlite" ? 32 : 80)
            GC.gc()
        end
    end
end

paired(ARGS)
