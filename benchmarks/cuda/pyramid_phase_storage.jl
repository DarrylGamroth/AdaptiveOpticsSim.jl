using AdaptiveOpticsSim, Statistics, Test
import CUDA
using AdaptiveOpticsSim.WavefrontSensors, AdaptiveOpticsSim.Optics
CUDA.allowscalar(false)
const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)

# Hold the packed FFT plans and input fixed while changing tilt storage.
function compare(n, width, count)
    stack = CUDA.zeros(ComplexF32, n, n, count)
    pair = Provider._packed_forward_plans(stack, width)
    mask = transpose(Provider._trial_input!(similar(stack, n, n)))
    candidate = (; pair, mask)
    input = Provider._trial_input!(similar(stack, width, width))
    phases = ntuple(_ -> Provider._trial_input!(similar(stack, width, count)), 2)
    weights = CUDA.ones(Float32, count)
    phasor = Optics._CenteringPhasor(Optics._fraunhofer_centering_phases(input, n))
    out = similar(stack, Float32, n, n)
    events = (CUDA.CuEvent(), CUDA.CuEvent())
    lazy = (; stack, input, phases, weights, phasor, out, events)
    planes = reshape(phases[1], width, 1, count) .* reshape(phases[2], 1, width, count)
    dense = merge(lazy, (; phases=planes))
    run!(t) = Provider._pyramid_trial!(t, candidate)
    run!(dense)
    reference = Array(out)
    run!(lazy)
    @test Array(out) == reference
    function fill_input!(t)
        target = pair[3].columns
        style = Backends.execution_style(stack)
        CUDA.record(first(events))
        Backends.launch_kernel_async!(style, WavefrontSensors.pyramid_modulation_batch_kernel!,
            target, input, t.phases, weights, phasor, div(n - width, 2), width, 1;
            ndrange=size(target))
        CUDA.record(last(events))
        CUDA.synchronize(last(events))
        return CUDA.elapsed(events...)
    end
    for (stage, f) in (("fill", fill_input!), ("batch", run!))
        for _ in 1:15
            f(dense)
            f(lazy)
        end
        times = zeros(2, 101)
        for i in axes(times, 2), j in (isodd(i) ? (1, 2) : (2, 1))
            times[j, i] = 1e6 * f(j == 1 ? dense : lazy)
        end
        println(join((n, stage, sizeof(planes), sum(sizeof, phases),
            median.(eachrow(times))...), ','))
    end
end

println("side,stage,dense_bytes,lazy_bytes,dense_us,lazy_us")
compare(768, 192, 16)
compare(960, 240, 24)
