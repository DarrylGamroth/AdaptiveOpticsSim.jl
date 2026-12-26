# julia --startup-file=no --project=. benchmarks/rolling_exposure.jl [repetitions]
# CPU only. Each half of a circular pupil has constant amplitude. A linear
# piston ramp on the right half sweeps the focal interference pattern.
using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.Detectors
using LinearAlgebra
using Statistics

function split_pupil(T, n, frequency)
    fixed = zeros(T, n, n)
    moving = similar(fixed)
    fill!(moving, 0)
    for j in 1:n, i in 1:n
        x, y = j - (n + 1) / 2, i - (n + 1) / 2
        x^2 + y^2 <= (0.38n)^2 || continue
        half = x < 0 ? fixed : moving
        half[i, j] = 100
    end
    pupil = zeros(Complex{T}, n, n)
    metadata = OpticalPlaneMetadata(PupilPlane(), pupil;
        coordinate_domain=MetricCoordinates(), sampling=(0.01, 0.01),
        spectral=MonochromaticChannel(650e-9), normalization=PhotonRateNormalization(),
        spatial_measure=CellIntegratedMeasure(), coherence=CoherentFieldCombination())
    field = ElectricField(metadata, pupil)
    camera = FraunhoferPropagation(field)
    calls = Ref(0)
    function render!(dest, t)
        calls[] += 1
        phase = Complex{T}(cispi(2frequency * t))
        @. pupil = fixed + phase * moving
        propagate!(dest, field, camera)
    end
    return render!, IntensityMap(field, camera), calls
end

# Recover the constant, cosine and sine terms from four optical phase settings.
# Integrate them analytically over each band's shutter, without the scheduler.
function exact_charge(render!, n, group, frequency, line, duration)
    rates = ntuple(4) do k
        values = zeros(n, n)
        render!(values, (k - 1) / (4frequency))
        values
    end
    a, b, c, d = rates
    reference = similar(a)
    for j in 1:n, i in 1:n
        mid = ((i - 1) ÷ group) * line + duration / 2
        s, r = sincospi(2frequency * mid)
        fringe = (a[i, j] - c[i, j]) * r + (b[i, j] - d[i, j]) * s
        reference[i, j] = duration * (a[i, j] + c[i, j] +
            sinc(frequency * duration) * fringe) / 2
    end
    return reference
end

function measure_frame!(run::F, timings, index) where {F}
    start = time_ns()
    run()
    timings[index] = (time_ns() - start) * 1e-6
end

function check_case(run::F, calls, reference) where {F}
    run()
    bytes = @allocated run()
    calls[] = 0
    output = copy(run())
    relative_error = norm(output - reference) / norm(reference)
    return (; output, relative_error, bytes, calls=calls[])
end

function benchmark_rolling(T, n, group, periods, repetitions)
    line = 1 / 8192
    duration = periods * line
    frequency = 0.375 / duration
    reference = exact_charge(first(split_pupil(Float64, n, frequency)), n, group,
        frequency, line, duration)
    render!, image, calls = split_pupil(T, n, frequency)
    function detector()
        timing = RollingShutter(line; row_group_size=group)
        return Detector(; T, exposure_duration=duration, noise=NoiseNone(),
            sensor=CMOSSensor(timing_model=timing), response_model=NullFrameResponse())
    end
    det = detector()
    point = InPlaceFrameSource(render!, (n, n))
    # Same midpoint nodes as one shared evaluation per interval. Independent
    # exposure averages repeat the optical work where adjacent bands overlap.
    scratch = zeros(T, n, n)
    function average!(dest, start, width)
        fill!(dest, 0)
        for k in 1:periods
            render!(scratch, start + (k - 0.5) * width / periods)
            dest .+= scratch
        end
        dest ./= T(periods)
    end
    independent = InPlaceExposureFrameSource(average!, (n, n))
    acq = prepare_detector_acquisition(detector(), image)
    shared = prepare_rolling_exposure(acq)
    refined = prepare_rolling_exposure(acq; samples_per_interval=4)
    runs = (start=() -> capture!(det, point),
        independent=() -> capture!(det, independent),
        shared=() -> capture!(render!, shared),
        refined=() -> capture!(render!, refined))
    checks = map(run -> check_case(run, calls, reference), runs)
    @assert isapprox(checks.shared.output, checks.independent.output; rtol=16eps(T))
    @assert checks.refined.relative_error < checks.shared.relative_error <
        checks.start.relative_error
    @assert checks.shared.calls == cld(n, group) + periods - 1
    @assert checks.independent.calls == cld(n, group) * periods
    timings = map(_ -> zeros(repetitions), runs)
    for iteration in 1:repetitions
        for index in eachindex(values(runs))
            i = mod1(index + iteration, length(runs))
            measure_frame!(runs[i], timings[i], iteration)
        end
    end
    for key in keys(runs)
        result = checks[key]
        times = timings[key]
        println(join((T, n, group, periods, key, result.calls, result.bytes,
            median(times), quantile(times, 0.95), result.relative_error), ','))
    end
    return nothing
end

BLAS.set_num_threads(1)
AdaptiveOpticsSim.Backends.set_fft_provider_threads!(1)
repetitions = isempty(ARGS) ? 51 : parse(Int, only(ARGS))
println("precision,n,rows_per_group,periods,method,evaluations,bytes,median_ms,p95_ms,relative_l2")
for T in (Float32, Float64)
    benchmark_rolling(T, 128, 8, 4, repetitions)
    benchmark_rolling(T, 256, 8, 8, repetitions)
end
