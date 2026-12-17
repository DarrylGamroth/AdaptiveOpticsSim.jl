# CPU Pyramid propagation only. All paths use the same prepared sensor.
using AdaptiveOpticsSim
using AdaptiveOpticsSim: Backends, WavefrontSensors
using AdaptiveOpticsSim.Optics
using FFTW, LinearAlgebra, Random

const W = WavefrontSensors
const execute! = Backends.execute_fft_plan!

function control!(front, input, _)
    return W._pyramid_native_rate!(front, input, Backends.launch_kernel!, execute!)
end

function fused!(front, input, _)
    ws = W.pyramid_propagation_workspace(front)
    return propagate_points!(front, input, ws, nothing)
end

function columns!(front, input, axes)
    return propagate_points!(front, input, W.pyramid_propagation_workspace(front), axes)
end

forward!(ws, _, ::Nothing) = execute!(ws.focal_field, ws.fft_plan)

function forward!(ws, active, plans)
    execute!(view(ws.focal_field, :, active), plans[1])
    return execute!(ws.focal_field, plans[2])
end

width(input::ElectricField) = size(input.values, 1)
width(input::PupilFunction) = size(input.opd, 1)

function modulate!(dest, front, input::ElectricField, k)
    return W._pyramid_modulated_electric_field!(dest, input.values, front.modulation, k)
end

function modulate!(dest, front, input::PupilFunction, k)
    T = eltype(input.opd)
    dx, dy = input.metadata.sampling
    amplitude = sqrt(T(W.photon_irradiance(front.source)) * T(dx * dy))
    cycles = T(2) / T(W.wavelength(front.source))
    phase = Base.broadcasted(cispi, Base.broadcasted(*, cycles, input.opd))
    return W._pyramid_modulated_pupil_field!(dest, input.amplitude, phase,
        front.modulation, k, amplitude)
end

function propagate_points!(front, input, ws, plans)
    @assert front.phase_mask.psf_centering
    n = width(input)
    active = (size(ws.field, 1) - n) ÷ 2 .+ (1:n)
    pupil = view(ws.field, active, active)
    phase = view(Optics._CenteringPhasor(ws.phasor), active, active)
    centered = view(ws.focal_field, active, active)
    out = ws.intensity
    fill!(out, 0)
    for k in 1:W.modulation_point_count(front.modulation)
        modulate!(pupil, front, input, k)
        fill!(ws.focal_field, 0)
        @. centered = pupil * phase
        forward!(ws, active, plans)
        @. ws.pupil_field = ws.focal_field * ws.pyramid_mask
        execute!(ws.pupil_field, ws.ifft_plan)
        @. out += abs2(ws.pupil_field)
    end
    return out
end

function compare!(io, name, front, input, plans)
    ws = W.pyramid_propagation_workspace(front)
    image = copy(control!(front, input, plans))
    field = copy(ws.pupil_field)
    methods = (control!, fused!, columns!)
    for method in methods
        check!(method, front, input, plans, field, image)
    end
    GC.gc()
    # All permutations balance order and immediate predecessor within each triplet.
    orders = ((1, 2, 3), (3, 2, 1), (2, 3, 1), (1, 3, 2), (3, 1, 2), (2, 1, 3))
    for block in 1:12
        for index in orders[mod1(block, length(orders))]
            measure!(io, name, block, methods[index], front, input, plans)
        end
        flush(io)
    end
end

function check!(method, front, input, plans, field, image)
    ws = W.pyramid_propagation_workspace(front)
    for buffer in (ws.field, ws.focal_field, ws.pupil_field, ws.intensity, ws.temp)
        fill!(buffer, NaN32)
    end
    result = method(front, input, plans)
    errors = (norm(ws.pupil_field - field) / norm(field),
        norm(result - image) / norm(image), abs(sum(Float64, result) / sum(Float64, image) - 1))
    println(method, " field, image and flux errors ", errors)
    @assert maximum(errors) < 5e-6
    measure!(devnull, "", 0, method, front, input, plans)
end

function measure!(io, name, block, method::F, front, input, plans) where {F}
    start = time_ns()
    bytes = @allocated method(front, input, plans)
    elapsed = time_ns() - start
    println(io, name, ',', block, ',', nameof(method), ',', elapsed, ',', bytes)
end

function benchmark(io, mode, name, width, n, samples, separation, edge, radius, points)
    T = Float32
    tel = Telescope(; resolution=width, diameter=T(8), central_obstruction=T(0.2), T)
    sensor = W.PyramidWFS(tel; pupil_samples=samples, n_pix_separation=separation,
        n_pix_edge=edge, modulation=radius, modulation_points=points, T)
    src = Source(; band=:custom, wavelength=T(750e-9), photon_irradiance=T(10), T)
    pupil = PupilFunction(tel; T)
    if mode == "field"
        input = ElectricField(pupil, src)
        randn!(Xoshiro(42), input.values)
        input.values .*= pupil.amplitude
        front = sensor.front_end
    elseif mode == "opd"
        input = pupil
        randn!(Xoshiro(42), input.opd)
        input.opd .*= T(100e-9)
        front = W.PyramidOpticalFrontEnd(sensor, src)
    else
        error("Expected field or opd")
    end
    ws = W.pyramid_propagation_workspace(front)
    @assert size(ws.field) == (n, n)
    @assert W.modulation_point_count(front.modulation) == points
    active = (n - width) ÷ 2 .+ (1:width)
    axis1 = plan_fft!(view(ws.focal_field, :, active), (1,); flags=FFTW.MEASURE)
    axis2 = Backends.plan_repeated_fft_backend!(ws.focal_field, (2,))
    println(name, " ", size(ws.field), " × ", points)
    compare!(io, name, front, input, (axis1, axis2))
end

FFTW.set_num_threads(1)
open(ARGS[2], "w") do io
    println(io, "shape,block,method,ns,host_bytes")
    benchmark(io, ARGS[1], "gpi2", 240, 960, 60, 60, 30, 3, 24)
    benchmark(io, ARGS[1], "copper", 480, 1024, 30, 2, 1, 5, 32)
end
