# Run with --threads=2. Give either the numerical libraries or the outer
# simulation team the two cores. Preparation and reset stay outside timing.
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using FFTW, LinearAlgebra, Test
include("Multirate.jl")
using .Multirate

const STOP = ModelTimestamp(10_000_000)
const RESOLUTION = 128
Threads.nthreads(:default) >= 2 || error("run this selector with --threads=2")

function check_parallel(runs, references, workers)
    @test all(==(STOP), run_until!(runs, STOP; workers))
    for (sim, ref) in zip(runs, references)
        @test statistics(sim) == statistics(ref)
        @test sim.owner.state.applied ≈ ref.owner.state.applied atol=2e-11
        @test sim.owner.readout_frame ≈ ref.owner.readout_frame rtol=8e-4
        @test science_frame(sim) ≈ science_frame(ref) rtol=8e-4
    end
    @test BLAS.get_num_threads() == FFTW.get_num_threads() == (workers == 2 ? 1 : 2)
end

function prepare_cases(path)
    return [prepare_simulation(; seed, path, resolution=RESOLUTION) for seed in 17:20]
end

function compare_threading(path)
    BLAS.set_num_threads(1)
    FFTW.set_num_threads(1)
    reference = prepare_cases(path)
    foreach(sim -> run_until!(sim, STOP), reference)
    runs = prepare_cases(path)
    check_parallel(runs, reference, 2)
    foreach(reset_simulation!, runs)
    check_parallel(runs, reference, 2)
    # FFTW embeds its thread count during planning. Rebuild every owner.
    BLAS.set_num_threads(2)
    FFTW.set_num_threads(2)
    runs = prepare_cases(path)
    check_parallel(runs, reference, 1)
    foreach(reset_simulation!, runs)
    check_parallel(runs, reference, 1)
end

function compare_batches(n)
    BLAS.set_num_threads(1)
    FFTW.set_num_threads(1)
    runs = prepare_cases(:native)
    run_until!(runs, STOP)
    expected = [copy(science_frame(sim)) for sim in runs]
    times = zeros(UInt64, n, 2)
    for i in 1:n
        for workers in (isodd(i) ? (1, 2) : (2, 1))
            foreach(reset_simulation!, runs)
            start = time_ns()
            run_until!(runs, STOP; workers)
            times[i, workers] = time_ns() - start
            @assert all(science_frame(sim) == image for (sim, image) in zip(runs, expected))
        end
    end
    for workers in 1:2
        ordered = sort(times[:, workers])
        println(workers, " Julia workers, four runs in ms (median, p95, max) ",
            map(p -> ordered[cld(n * p, 100)] / 1e6, (50, 95, 100)))
    end
end

function main()
    blas, fft = BLAS.get_num_threads(), FFTW.get_num_threads()
    try
        @testset "CPU trajectory and library thread budgets" begin
            compare_threading(:native)
            compare_threading(:proper)
        end
        "--benchmark" in ARGS && compare_batches(20)
    finally
        BLAS.set_num_threads(blas)
        FFTW.set_num_threads(fft)
    end
end

main()
