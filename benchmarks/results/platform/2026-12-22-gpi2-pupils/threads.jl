isdefined(Main, :with_loop) || include("loop.jl")

function measure(n, fft, blas)
    GC.gc()
    B.set_fft_provider_threads!(fft)
    BLAS.set_num_threads(blas)
    @assert B.FFTW.get_num_threads() == fft && BLAS.get_num_threads() == blas
    return with_loop(n, 1) do system, controller, limits, constraints
        p = system.graph.nodes.pyramid.owner.prepared
        tiled = p.workspace.pyramid_mask isa Transpose
        valid = aperture(system)
        incident = Float64[]
        residual = Float64[]
        samples = map(1:18) do i
            timing = cycle!(system, controller, limits, constraints)
            @assert timing.sequence == i
            push!(incident, rms_nm(system, :atmosphere_opd, valid))
            push!(residual, rms_nm(system, :pupil_opd, valid))
            return timing
        end
        @assert all(isfinite, residual) && residual[end] < incident[end]
        tail = samples[7:end]
        plant_ms = median(getproperty.(tail, :plant))
        control_ms = median(getproperty.(tail, :controller))
        times = getproperty.(tail, :total)
        return (; tiled, plant_ms, control_ms, total=median(times), p95=quantile(times, 0.95),
            incident, residual, clipped=sum(f -> f.clipped, samples))
    end
end

function sweep(io, n)
    baseline = measure(n, 1, 1)
    function record(label, fft, blas, sample=measure(n, fft, blas))
        @assert isapprox(sample.incident, baseline.incident; rtol=1e-4)
        values = (sample.plant_ms, sample.control_ms, sample.total, sample.p95,
            last(sample.residual), maximum(abs, sample.residual .- baseline.residual))
        row = join((n, label, fft, blas, sample.tiled, round.(values; sigdigits=7)...,
            sample.clipped), ',')
        println(io, row)
        flush(io)
        println(row)
        flush(stdout)
        return sample
    end
    record("baseline", 1, 1, baseline)
    counts = (1, 2, 4, 8)
    fft = [baseline; [record("fft", k, 1) for k in counts[2:end]]]
    blas = [baseline; [record("blas", 1, k) for k in counts[2:end]]]
    best_fft = counts[argmin(getproperty.(fft, :total))]
    best_blas = counts[argmin(getproperty.(blas, :control_ms))]
    record("combined", best_fft, best_blas)
    record("repeat", 1, 1)
end

function run_timings()
    @assert Threads.nthreads() >= 8
    open(joinpath(work, "threads.csv"), "w") do io
        println(io, "pupil,trial,fft_threads,blas_threads,tiled,plant_ms,controller_ms," *
            "loop_ms,p95_ms,final_nm,max_delta_nm,constraint_entries")
        foreach(n -> sweep(io, n), sizes)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && run_timings()
