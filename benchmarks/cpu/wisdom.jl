# Run each mode in a separate process. See benchmarks/results/cpu/fresnel.md.
using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.AlgorithmGraphs
using FFTW, LinearAlgebra, Statistics, Test, TOML
include(joinpath(@__DIR__, "../../test/optical_train_graph.jl"))

function prepare_drift(field, path)
    return Backends.with_measured_ffts(; wisdom_path=path) do
        FresnelPropagation(field; distance_m=45.0)
    end
end

function replay(n, mode, path)
    # Two Fourier modes acquire different analytic Fresnel phase shifts.
    phase(k) = cispi(-800e-9 * 45 * k / (n * 0.003)^2)
    a = [cispi(2 * (3i - 4j) / n) for i in 0:n-1, j in 0:n-1]
    b = [0.5cispi(2 * (i + 2j) / n) for i in 0:n-1, j in 0:n-1]
    field = train_graph_field(a + b)
    reference = phase(25) .* a .+ phase(5) .* b
    GC.gc()
    setup = @timed prepare_drift(field, path)
    drift = setup.value
    out = ElectricField(field, drift)
    run!() = Optics.propagate!(out, field, drift)
    for _ in 1:3
        run!()
    end
    times = [(@elapsed run!()) * 1000 for _ in 1:21]
    bytes = @allocated run!()
    err = norm(field_values(out) - reference) / norm(reference)
    @test err < 2e-12
    @test bytes == 0
    println(join((mode, n, 1000setup.time, setup.bytes, median(times), bytes, err,
        isnothing(path) ? 0 : filesize(path)), ','))
end

function main(mode, dir)
    FFTW.set_num_threads(1)
    BLAS.set_num_threads(1)
    mode in ("measure", "save", "reuse", "verify") || error("unknown mode")
    mktempdir(dir) do tmp
        probe = train_graph_field(ones(ComplexF64, 17, 17))
        warm = joinpath(tmp, "warm")
        prepare_drift(probe, nothing)
        prepare_drift(probe, warm)
        prepare_drift(probe, warm)
    end
    for n in (128, 480, 512, 1024)
        path = joinpath(dir, "drift-$n.wisdom")
        mode == "save" && @assert !ispath(path)
        if mode == "verify"
            # No measured search is permitted in this independent reader.
            FFTW.forget_wisdom()
            @assert isfile(path)
            Backends.with_measured_ffts(; wisdom_path=path) do
                for plan! in (FFTW.plan_fft!, FFTW.plan_bfft!)
                    plan!(zeros(ComplexF64, n, n); flags=FFTW.MEASURE | FFTW.WISDOM_ONLY)
                end
            end
        else
            mode == "reuse" && @assert isfile(path)
            replay(n, mode, mode == "measure" ? nothing : path)
        end
    end
end

main(ARGS...)
