# Run in a fresh process from the simulations checkout. Switch only between complete steps.
include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))
const AG = AdaptiveOpticsSim.AlgorithmGraphs
const baseline = Ref(false)

function AG._validate_intensity(a::Matrix{<:Union{Float32, Float64}})
    ok = baseline[] ? invoke(AG._intensity_valid, Tuple{Any}, a) : AG._intensity_valid(a)
    ok || error("invalid intensity")
end

function trial!(a, i, old)
    baseline[] = old
    return sample!(a, i)
end

function run_pair(io, label, a, b, pairs)
    for i in 1:20
        trial!(a, i, true)
        trial!(b, i, false)
    end
    GC.gc()
    for j in 1:pairs
        i = j + 20
        if isodd(j)
            at, aa = trial!(a, i, true)
            bt, ba = trial!(b, i, false)
        else
            bt, ba = trial!(b, i, false)
            at, aa = trial!(a, i, true)
        end
        @assert aa == ba == 0
        if hasproperty(a, :products) && i % a.interval == 0
            @assert a.counts == b.counts && all(==(i ÷ a.interval), values(a.counts))
            @assert all(isequal(x, y) for (x, y) in zip(a.products, b.products))
        end
        println(io, join((label, j, at, bt, aa, ba), ','))
    end
    flush(io)
end

function main_pair(args)
    output, wisdom, config = args
    @assert Threads.nthreads(:default) == 8
    B.configure_fftw_threading!(:native)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(8)
    B.FFTW.forget_wisdom()
    B.FFTW.import_wisdom(wisdom)
    open(output, "w") do io
        println(io, "plant,pair,base_ms,variant_ms,base_bytes,variant_bytes")
        for T in (Float32, Float64)
            image = ones(T, 512, 512)
            scan = (; step=(_ -> AG._validate_intensity(image)))
            run_pair(io, string(T), scan, scan, 200)
        end
        a, b = B.with_measured_ffts() do
            spiders(config), spiders(config)
        end
        @assert !any(id.name in ("CUDA", "AMDGPU") for id in keys(Base.loaded_modules))
        run_pair(io, "spiders", a, b, 120)
    end
end
main_pair(ARGS)
