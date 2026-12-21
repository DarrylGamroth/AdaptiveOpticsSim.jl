include("support/paired_samples.jl")
using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.Detectors
using KernelAbstractions: @kernel, @index, get_backend
const B = AOS.Backends
const O = AOS.Optics
prepare_run(f, ::Nothing) = (f, 0)
include("support/entrance_transforms.jl")

# Input dimensions define a packed rectangle. A full field carries no support promise.
function first_drift!(camera, action, input)
    if input === camera.entrance
        action()
    else
        all(size(input) .<= size(camera.field)) || throw(DimensionMismatch())
        if input !== camera.field
            Base.mightalias(input, camera.field) && throw(ArgumentError("partial field alias"))
            center!(camera.field, input)
        end
        O._enqueue_fresnel!(camera.field, camera.transfer, camera.native)
    end
    return camera.field
end

function build_camera(T, n, p)
    wavelength = 1.55e-6
    dx = 0.012 / p
    frequency = [min(i, n - i) / (n * dx) for i in 0:n-1]
    axis(z) = Complex{T}.(cispi.((-wavelength * z) .* frequency.^2))
    transfer(z) = storage(axis(z) .* transpose(axis(z)))
    lens = storage(Complex{T}.(cispi.((-dx^2 / (wavelength * 0.3)) .* ((1:n) .- (n÷2 + 1)).^2)))
    entrance = storage(zeros(Complex{T}, p - 2, p))
    field = similar(entrance, n, n)
    rate = storage(zeros(T, n, n))
    metadata = OpticalPlaneMetadata(DetectorPlane(), rate; coordinate_domain=MetricCoordinates(),
        sampling=(dx, dx), normalization=PhotonRateNormalization(),
        spatial_measure=CellIntegratedMeasure(), coherence=IncoherentIntensityAddition(),
        spectral=MonochromaticChannel(T(wavelength)))
    detector = Detector(noise=NoiseNone(), qe=one(T), exposure_duration=one(T),
        T=T, backend=selector)
    acquisition = prepare_detector_acquisition(detector, IntensityMap(metadata, rate))
    native = O._NativeFresnelFFT(B._prepare_inplace_fft(B.plan_fft_backend!(field)),
        B._prepare_inplace_fft(B.plan_ifft_backend!(field)))
    downstream = on_cuda ? native : O._NativeFresnelFFT(B.plan_repeated_fft_backend!(field),
        B.plan_repeated_ifft_backend!(field))
    weights = storage(axis(0.04))
    axes_transfer = O._SeparableFresnel{Complex{T},typeof(weights)}(weights)
    return (; field, entrance, rate, native, downstream, axes_transfer, transfer=transfer(0.04), focus=transfer(0.3),
        lens, acquisition, rng=runtime_rng(37))
end

function propagate!(c, action)
    first_drift!(c, action, c.entrance)
    c.field .*= c.lens .* transpose(c.lens)
    O._enqueue_fresnel!(c.field, c.focus, c.downstream)
    c.rate .= abs2.(c.field)
    return capture!(c.acquisition, c.rng)
end

function strategy(c, name; fft_only=false)
    (; field, entrance, native) = c
    transfer = fft_only ? nothing : c.transfer
    n, p = size(field, 1), size(entrance, 2)
    measured = name in (:measured_transposed, :measured_strided, :measured_pruned)
    if name == :native
        return first(prepare_native(nothing, field, entrance, transfer, native)), 0
    elseif name == :axes
        return first(prepare_native(nothing, field, entrance, fft_only ? nothing : c.axes_transfer, native)), 0
    elseif name == :measured
        fft = O._NativeFresnelFFT(B.plan_repeated_fft_backend!(field),
            B.plan_repeated_ifft_backend!(field))
        return first(prepare_native(nothing, field, entrance, transfer, fft)), 0
    elseif name in (:strided, :measured_strided)
        strip = similar(field, n, p)
        return first(prepare_strided(nothing, field, entrance, strip, transfer,
            measured ? c.downstream.inverse : native.inverse; measured)), sizeof(strip)
    end
    strip = name in (:pruned, :measured_pruned) ? similar(field, n, p) : field
    extra = sizeof(field) + (strip === field ? 0 : sizeof(strip))
    return first(prepare_split(nothing, field, entrance, strip, transfer; measured)), extra
end

function check_camera(c, action, T)
    p = size(c.entrance, 2)
    reference = first(strategy(c, :native))
    errors = zeros(4)
    for tilt in (0, 1)
        pupil = Complex{T}[(0.8 + 0.1sin(i - 0.3j)) * cispi(tilt * 3(i - 0.4j) / p)
            for i in 1:p-2, j in 1:p]
        pupil[1, end] = 2im
        pupil[end, 1] = -1
        copyto!(c.entrance, pupil)
        reference()
        expected = copy(Array(c.field))
        image = copy(Array(propagate!(c, reference)))
        fill!(c.field, Complex{T}(NaN, NaN))
        action()
        actual = Array(c.field)
        field = norm(actual - expected) / norm(expected)
        # Phase is unstable at a null. This cutoff is for reporting only.
        valid = abs.(expected) .> 0.01maximum(abs, expected)
        phase = maximum(abs, angle.(actual[valid] .* conj.(expected[valid])))
        observed = Array(propagate!(c, action))
        flux = abs(sum(Float64, observed) / sum(abs2, ComplexF64.(pupil)) - 1)
        detector = norm(observed - image) / norm(image)
        errors .= max.(errors, (field, phase, flux, detector))
    end
    tol = T === Float32 ? 5e-5 : 1e-11
    @assert maximum(errors) < tol
    # A changed input can illuminate any pixel, including a previously omitted column.
    full = similar(c.field)
    fill!(full, 0)
    fill!(view(full, 1:1, 1:1), 1)
    copyto!(c.field, full)
    O._enqueue_fresnel!(c.field, c.transfer, c.native)
    expected = copy(Array(c.field))
    observed = Array(first_drift!(c, action, full))
    @assert norm(expected) > 0 && isapprox(observed, expected; rtol=tol)
    copyto!(c.field, full)
    inplace = Array(first_drift!(c, action, c.field))
    @assert isapprox(inplace, expected; rtol=tol)
    return errors
end

# Count the backing arrays simultaneously required for the prepared replay.
# FFT library work areas and the validation copies are outside this scope.
function camera_bytes(c)
    buffers = IdSet{AbstractArray}()
    for owner in (c.acquisition.state, c.acquisition.workspace, c.acquisition.products)
        for key in fieldnames(typeof(owner))
            a = getfield(owner, key)
            a isa AbstractArray && push!(buffers, a)
        end
    end
    return sum(sizeof, buffers) + array_bytes((c.entrance, c.field, c.transfer, c.focus,
        c.lens, c.rate, c.axes_transfer.axis))
end

function measure_camera(io, T, n, p)
    GC.gc(true)
    on_cuda && CUDA.reclaim()
    start = time_ns()
    c = build_camera(T, n, p)
    sync_device()
    common = (time_ns() - start) / 1e6
    names = on_cuda ? (:native, :axes, :transposed, :strided, :pruned) :
        (:native, :axes, :measured, :transposed, :strided, :pruned,
            :measured_transposed, :measured_strided, :measured_pruned)
    for name in names
        GC.gc(true)
        sync_device()
        start = time_ns()
        action, extra = strategy(c, name)
        sync_device()
        setup = (time_ns() - start) / 1e6
        errors = check_camera(c, action, T)
        get(ENV, "CHECK_ONLY", "") == "1" && continue
        count = n == 3072 && !on_cuda ? 9 : 31
        isolated = samples(action, count)
        frame = samples(() -> propagate!(c, action), count)
        live = camera_bytes(c) + extra
        transform, _ = strategy(c, name; fft_only=true)
        pair = samples(transform, count)
        sync_device()
        println(io, join((ARGS[1], T, n, p, name, count, common, setup, extra, live,
            errors..., pair[4], isolated[4], frame...), ','))
        flush(io)
    end
end

open(ARGS[2], "w") do io
    println(io, "backend,type,n,p,layout,count,common_ms,setup_ms,extra_B,live_peak_B,field,phase_rad,flux,detector,fft_pair_us,drift_us," * sample_names)
    for T in (Float32, Float64)
        warm = build_camera(T, 128, 32)
        for name in (:native, :axes, :transposed, :pruned, :strided, :measured)
            on_cuda && name == :measured && continue
            strategy(warm, name)
        end
        camera_bytes(warm)
        for (n, p) in ((512, 63), (1024, 102), (3072, 240))
            measure_camera(io, T, n, p)
        end
    end
end
