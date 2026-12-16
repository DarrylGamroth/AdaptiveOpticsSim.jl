# One forward transform at the two relay grid sizes. Padding includes both copies.
using Proper, FFTW, Random, LinearAlgebra, Statistics, Profile
BLAS.set_num_threads(1)
@assert Threads.nthreads() == 4

function sample!(x, input, plan)
    copyto!(x, input)
    sample = @timed plan * x
    @assert sample.value === x && iszero(sample.compile_time)
    return sample.time, sample.bytes
end

function verify!(x, input, plan, ref)
    copyto!(x, input)
    @assert plan * x === x
    err = norm(ComplexF64.(x) - ref) / norm(ref)
    @assert err < 5e-5
    return err
end

function benchmark(n)
    x = Matrix{ComplexF32}(undef, n, n)
    input = randn(MersenneTwister(17), ComplexF32, n, n)
    FFTW.set_num_threads(1)
    reference = fft(ComplexF64.(input))
    for workers in (1, 4)
        FFTW.set_num_threads(workers)
        ws = Proper.fft_workspace(Proper.RunContext(typeof(x)))
        forward, backward = Proper.ensure_fft_plans!(ws, n, n)
        chosen = Proper._padded_propagation_ffts!(ws, forward, backward)
        storage = similar(x, n + 24, n)
        scratch = view(storage, 1:n, :)
        padded = Proper.PaddedFFTPlan(storage, plan_fft!(scratch; flags=FFTW.ESTIMATE))
        pair = (forward, padded)
        results = [Float64[], Float64[]]
        bytes = [Int[], Int[]]
        errors = [verify!(x, input, plan, reference) for plan in pair]
        for i in 1:28
            for k in (isodd(i) ? (1, 2) : (2, 1))
                seconds, host = sample!(x, input, pair[k])
                if i > 4
                    push!(results[k], 1e3 * seconds)
                    push!(bytes[k], host)
                end
            end
        end
        for k in 1:2
            println(join((n, workers, k == 1 ? "dense" : "padded",
                (k == 1) == isnothing(chosen), median(results[k]), minimum(results[k]),
                maximum(results[k]), median(bytes[k]), errors[k]), ","))
        end
        if workers == 4
            copyto!(x, input)
            Profile.Allocs.clear()
            Profile.Allocs.@profile sample_rate=1.0 forward * x
            allocs = Profile.Allocs.fetch().allocs
            println(stderr, "fft ", n, " allocations ", length(allocs), " via spawnloop ",
                count(a -> any(f -> occursin("spawnloop", string(f.func)), a.stacktrace), allocs))
        end
    end
end

println("side,fft_threads,layout,default_layout,median_ms,min_ms,max_ms,host_bytes,field_relative")
benchmark(1024)
benchmark(480)
@assert !any(k -> k.name in ("CUDA","CUDACore","AMDGPU"),keys(Base.loaded_modules))
