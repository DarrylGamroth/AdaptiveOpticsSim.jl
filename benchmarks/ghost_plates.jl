# CPU only. Each TSV row is a label, thickness (m), wavelength (m) and phase index.
# julia --startup-file=no --threads=1 --project=. benchmarks/ghost_plates.jl 8 cases.tsv [reference_dir]
# Optionally generate reference_dir with ghost_plates.py before running.
# Example input from the shell: printf 'plate\t0.002\t1.55e-6\t1.5\n' > cases.tsv
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using LinearAlgebra, Statistics

# Three exact eigenfunctions on a periodic grid, independent of FFT and path code.
function plate_modes(n, width, d, λ, index)
    r = ((index - 1) / (index + 1))^2
    carrier = cispi(4 * index * d / λ)
    modes = ((0, 0, 1.0), (3, -2, 0.22 - 0.04im), (11, 5, -0.09 + 0.17im))
    u, direct, echo, derivative, airy = ntuple(_ -> zeros(ComplexF64, n, n), 5)
    for (a, b, amplitude) in modes
        wave = [amplitude * cispi(2 * (a * i + b * j) / n) for i in 0:(n - 1), j in 0:(n - 1)]
        rate = -π * λ * (a^2 + b^2) / (index * width^2)
        transfer = cis(rate * d)
        first = (1 - r) * transfer
        next = r * transfer^2
        u .+= wave
        direct .+= first .* wave
        echo .+= (first * next) .* wave
        slope = rate + (3 * rate + 4π * index / λ) * carrier * next
        derivative .+= (1e-7im * first * slope) .* wave
        airy .+= (first / (1 - carrier * next)) .* wave
    end
    field = direct + carrier * echo
    column(v) = vec(2 .* real.(conj.(field) .* v))
    jacobian = hcat(column(derivative), column(carrier * echo))
    return (; u, direct, echo, field, jacobian, image=abs2.(field), full=abs2.(airy))
end

function plate_times(f)
    for _ in 1:5
        f()
    end
    heap_bytes = @allocated f()
    GC.gc()
    times = [1e3 * @elapsed(f()) for _ in 1:50]
    return (; median_ms=median(times), p95_ms=quantile(times, 0.95), heap_bytes)
end

function benchmark_plate(::Type{T}, n, d, λ, index, threads; reference=nothing) where {T}
    index > 1 || throw(ArgumentError("expected a plate with index above unity"))
    width = 0.0064
    oracle = plate_modes(n, width, d, λ, index)
    u = Complex{T}.(oracle.u)
    meta = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
        sampling=(width / n, width / n), spectral=MonochromaticChannel(λ))
    input = ElectricField(meta, u)
    faces = (Optics.OpticalInterface(), Optics.OpticalInterface())
    gaps = (Optics.OpticalLayer(index, d),)
    modes = (Optics.GhostPerturbation(gap=1, thickness_m=1e-7),
        Optics.GhostPerturbation(face=1, reflection_gain=1))
    paths(bounces) = Optics.prepare_ghost_paths(input, faces, gaps;
        fft_threads=threads, max_bounces=bounces)
    setup() = Optics.prepare_ghost_response(input, faces, gaps, modes; fft_threads=threads)
    model = paths(2)
    J = setup()
    x = T[0.4, -0.7]
    w = T.(0.7 .+ cos.((1:(n * n)) .* 0.013))
    v, g = similar(w), similar(x)
    if n == 256
        propagate = plate_times(() -> Optics.propagate_ghost_paths!(model))
        jvp = plate_times(() -> mul!(v, J, x))
        vjp = plate_times(() -> mul!(g, J', w))
        diagnosis = plate_times(() -> Optics.ghost_path_metrics!(model))
        preparation = plate_times(setup)
        println((; T, n, threads, propagate, jvp, vjp, diagnosis, preparation,
            model_bytes=Base.summarysize(model), response_bytes=Base.summarysize(J)))
    end
    metrics = Optics.ghost_path_metrics!(model)
    mul!(v, J, x)
    mul!(g, J', w)
    results = (; direct=model.envelopes[1], echo=model.envelopes[2], image=model.image,
        jvp=v, vjp=g)
    analytic = (; oracle.direct, oracle.echo, oracle.image,
        jvp=oracle.jacobian * x, vjp=oracle.jacobian' * w)
    rel(a, b) = norm(a - b) / norm(b)
    errors = map(rel, results, analytic)
    power = only(metrics.paths).relative_power
    reflectance = ((index - 1) / (index + 1))^2
    # The first omitted field on each Fourier mode scales as R^(rounds+1).
    rounds = max(8, ceil(Int, log(1e-10) / log(reflectance)) - 1)
    full = Optics.propagate_ghost_paths!(paths(2 * rounds))
    tol = T == Float32 ? 2e-4 : 1e-9
    field_error = rel(J.plan.reference, oracle.field)
    full_error = rel(full, oracle.full)
    truncation = rel(model.image, oracle.full)
    println((; T, n, power, errors, field_error, full_error, truncation))
    @assert maximum(errors) < tol && field_error < tol && full_error < tol
    @assert isapprox(power, reflectance^2; rtol=tol)
    expected = sum(oracle.image) / sum(abs2, oracle.direct) - 1
    @assert isapprox(metrics.fractional_change, expected; atol=tol)
    if !isnothing(reference)
        external = map(keys(results)) do key
            values = getproperty(results, key)
            buffer = similar(values, eltype(values) <: Real ? Float64 : ComplexF64)
            read!(string(reference, "-", key), buffer)
            return rel(values, buffer)
        end
        println((; T, n, external))
        @assert maximum(external) < tol
    end
    return metrics
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    length(ARGS) in (2, 3) || error("expected FFT threads, cases.tsv and optional reference directory")
    threads = parse(Int, ARGS[1])
    Backends.configure_fftw_threading!(:native)
    Backends.with_measured_ffts() do
        for (i, line) in enumerate(eachline(ARGS[2]))
            label, d, λ, index = split(line, '\t')
            println("case ", i, " ", label)
            inputs = parse.(Float64, (d, λ, index))
            for n in (128, 256), T in (Float32, Float64)
                reference = n == 256 && length(ARGS) == 3 ? joinpath(ARGS[3], string(i)) : nothing
                benchmark_plate(T, n, inputs..., threads; reference)
            end
        end
    end
end
