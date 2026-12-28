# Run on a CPU with the AOS test dependencies. The measurements below are
# approximate readings of published plots, not manufacturer calibrations.
import AdaptiveOpticsSim.Optics as O
using LinearAlgebra, Statistics, Test
BLAS.set_num_threads(1)

function single_channel()
    tel = O.Telescope(; resolution=4, diameter=1.0)
    topology = O.SampledActuatorTopology(zeros(2, 1))
    # A unit response at every pixel makes the borrowed OPD easy to read.
    return O.DeformableMirror(tel; topology,
        influence_model=O.MeasuredInfluenceFunctions(ones(16, 1)))
end

# Le Bouquin et al., NAOMI, Fig. 7 and Table 1.
# https://messenger.eso.org/public/archives/announcements/pdf/ann18089b.pdf#page=9
# Approximate the orange increments at 4 kHz. Resolve intersample extrema
# on a finer clock by placing zeros between nonzero increments.
function step_metrics(frequency, peak_db; shaped=true)
    dt = 1e-5
    weights = zeros(126)
    weights[1:25:end] .= (2, 3, 4, 3, 2, 1)
    # Map the continuous resonance peak to damping of a unity-gain oscillator.
    damping = sqrt((1 - sqrt(1 - 10.0^(-peak_db/10))) / 2)
    response = O.prepare_dm_response(single_channel(); sample_period_s=dt,
        natural_frequency_hz=frequency, damping_ratio=damping,
        shaping=shaped ? weights : [1.0])
    O.set_command!(response, [1e-6])
    y = [O.advance_response!(response)[1] * 1e6 for _ in 1:1000]
    return (; frequency, peak_db, rise_ms=1e3 * dt * findfirst(>=(0.9), y),
        overshoot_pct=100 * (maximum(y) - 1))
end

function naomi()
    # Representative parameters within the modal band. Neither a specific
    # serial number nor the response of the global piston mode is identified.
    bare = step_metrics(900, 20; shaped=false)
    shaped = step_metrics(900, 20)
    println((; bare, shaped))
    @test shaped.overshoot_pct < bare.overshoot_pct
    @test 3 <= shaped.overshoot_pct <= 5
    @test abs(shaped.rise_ms - 1.0) <= 0.25  # one original drive tick
    sweep = [step_metrics(f, db) for f in 700:50:900, db in 15:5:25]
    println((; modal_rise_ms=extrema(getproperty.(sweep, :rise_ms)),
        modal_overshoot_pct=extrema(getproperty.(sweep, :overshoot_pct))))
end

# Lozi et al. Fig. 3a, actuator (50,10), https://arxiv.org/pdf/2407.19188#page=6
# Read the midline of the up/down ramps in plotted microns. Carry the ordinate
# through a unit channel without inferring an additional reflection factor.
function subaru_stroke()
    stroke = (; commands=[-0.6, -0.3, 0.0, 0.3, 0.6],
        coefficients=1e-6 .* [-2.98; -1.53; 0.0; 1.62; 3.24;;])
    r = O.prepare_dm_response(single_channel(); sample_period_s=1, stroke)
    # Keep all 16 non-knot plot points. The figure spans -0.60 to 0.60
    # with 0.06 spacing. Use the midpoint of the two traces at each marker.
    checks = [0.06 * j for j in -10:10 if j % 5 != 0]
    measured = [-2.70, -2.41, -2.12, -1.83, -1.23, -0.92, -0.62, -0.30,
        0.32, 0.64, 0.97, 1.30, 1.96, 2.28, 2.60, 2.92]
    predicted = map(checks) do x
        O.set_command!(r, [x])
        O.advance_response!(r)[1] * 1e6
    end
    # Allow for visual read-off and branch separation. This is a static
    # approximation to a ramp, not a hysteresis model.
    maximum_error_um = maximum(abs, predicted - measured)
    println((; maximum_error_um, rms_um=sqrt(mean(abs2, predicted - measured))))
    @test maximum_error_um <= 0.08
end

function measure(f, x)
    f(x)
    bytes = @allocated f(x)
    us = [1e6 * (@elapsed f(x)) for _ in 1:501]
    return (; median_us=median(us), p95_us=quantile(us, 0.95), bytes)
end

function timing()
    tel = O.Telescope(; resolution=128, diameter=1.0, T=Float32)
    dm = O.DeformableMirror(tel; n_act=17, T=Float32)
    O.set_command!(dm, range(-1f-6, 1f-6; length=17^2))
    static = measure(O.update_surface!, dm)
    stroke = (; commands=[-1e-6, 0.0, 1e-6], coefficients=[-0.95e-6; 0; 1e-6;;])
    options = (; sample_period_s=0.00025, natural_frequency_hz=900, damping_ratio=0.05,
        shaping=(2, 3, 4, 3, 2, 1), stroke)
    fast = measure(O.advance_response!, O.prepare_dm_response(dm; options...))
    println((; static, fast))
end

naomi()
subaru_stroke()
timing()
