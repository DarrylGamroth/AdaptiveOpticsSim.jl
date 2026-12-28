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

# Approximate digitization of the upper large-amplitude envelope in Lozi
# et al. Fig. 3b, in plotted waves. Use a common scale which cancels on
# readout. No wavelength, command amplitude or serial-specific gain is inferred.
function subaru_memory()
    t = [40, 115, 170, 305, 460, 590, 895, 1200, 1490]
    y = [7.78, 8.05, 8.14, 8.37, 8.46, 8.55, 8.60, 8.73, 8.78]
    # Fit the first positive hold only. Profile out the instantaneous
    # amplitude and lagged amplitude for each trial time constant.
    function trial(tau)
        design = hcat(ones(length(t)), 1 .- exp.(-t ./ tau))
        coefficients = design \ y
        return (; tau, coefficients, residual=norm(design * coefficients - y))
    end
    fit = argmin(x -> x.residual, trial.(1:1800))
    initial, drift = fit.coefficients
    unit = 1e-6
    r = O.prepare_dm_response(single_channel(); sample_period_s=1.0,
        creep=(time_constant_s=fit.tau, fraction=drift/initial))
    O.set_command!(r, [initial * unit])
    peak = O.advance_response!(r, 1800)[1] / unit
    function segment(r, u)
        O.set_command!(r, [initial * u * unit])
        # Sample 1, 5, 10, 15 and 25 minutes into the next half hour.
        trace = [O.advance_response!(r, ticks)[1] / unit for ticks in (60, 240, 300, 300, 600)]
        O.advance_response!(r, 300)
        return trace
    end
    release, reverse, recovery = segment(r, 0), segment(r, -1), segment(r, 0)
    # Compare the envelope, not a tracked individual trace. The negative
    # command is assumed to have equal magnitude. The plot shows asymmetry.
    released = [1.2, 0.54, 0.36, 0.27, 0.18]
    reversed = [-7.0, -7.5, -7.7, -7.83, -7.92]
    recovered = [-1.0, -0.50, -0.27, -0.18, -0.09]
    rms(x) = sqrt(mean(abs2, x))
    println((; tau_s=fit.tau, initial, drift, peak, fit_rms=fit.residual/sqrt(length(y)),
        release_rms=rms(release - released), reverse_rms=rms(reverse - reversed),
        recovery_rms=rms(recovery - recovered)))
    @test rms(release - released) < rms(released)
    @test rms(recovery - recovered) < rms(recovered)
    @test all(<(0), reverse) && issorted(reverse; rev=true)

    # Sensitivity to the unknown negative command. Estimate its effective
    # stroke from just the first negative reading after 60 s, then score
    # both models on the same four later points. The plot alone cannot
    # distinguish unequal drive amplitudes from unequal physical gains.
    fraction = drift/initial
    decay = exp(-1800/fit.tau)
    tail = drift * (1-decay) * decay * exp(-60/fit.tau)
    negative = (first(reversed) - tail) / (1 + fraction * (1-exp(-60/fit.tau)))
    curve = (commands=unit .* [-initial, 0, initial],
        coefficients=unit .* [negative; 0; initial;;])
    calibrated = O.prepare_dm_response(single_channel(); sample_period_s=1.0,
        creep=(time_constant_s=fit.tau, fraction=fraction), stroke=curve)
    O.set_command!(calibrated, [initial * unit])
    O.advance_response!(calibrated, 1800)
    O.set_command!(calibrated, [0.0])
    O.advance_response!(calibrated, 1800)
    adjusted = segment(calibrated, -1)
    baseline_rms = rms(reverse[2:end] - reversed[2:end])
    adjusted_rms = rms(adjusted[2:end] - reversed[2:end])
    println((; negative, baseline_rms, adjusted_rms))
    @test first(adjusted) ≈ first(reversed)
    @test adjusted_rms < baseline_rms
end

# Briguglio et al. §3.2, Fig. 8.
# https://ao4elt6.copl.ulaval.ca/proceedings/401-7Yp3-251.pdf#page=6
# RMS *change* from the first frame after excitation stops. Calibrate
# the 0.20 UC plateau (~90 nm) and approximate 90% time (~1 minute).
# Use an equivalent constant mean power since the random commands and
# spatial map are unavailable. Compare scalar RMS on the plotted scale.
function dm277_cooling()
    # An illustrative zero-mean focus pattern, normalized to unit RMS.
    pattern = [(i-2.5)^2 + (j-2.5)^2 for i in 1:4, j in 1:4]
    pattern .-= mean(pattern)
    pattern ./= sqrt(mean(abs2, pattern))
    mode = (; time_constant_s=25.0, power_weights=[1.0],
        opd_per_power=pattern .* (90e-9 / 0.20^2))
    # Isolate thermal deformation from the static influence channel.
    stroke = (commands=[-1, 1], coefficients=zeros(2, 1))
    r = O.prepare_dm_response(single_channel(); sample_period_s=1.0, thermal=mode, stroke)
    function relative_rms(sigma)
        O.set_command!(r, [sigma])
        O.reset_response!(r; equilibrate=true)
        O.set_command!(r, [0.0])
        reference = copy(O.surface_opd(r))
        return [1e9 * sqrt(mean(abs2, O.advance_response!(r, ticks) - reference))
            for ticks in (30, 30, 120)]
    end
    for (sigma, plateau_nm) in ((0.10, 23), (0.15, 54), (0.20, 90))
        response_nm = relative_rms(sigma)
        println((; sigma, response_nm, plateau_nm))
        @test issorted(response_nm)
        @test abs(last(response_nm) - plateau_nm) <= 5 # approximate trace scatter in nm
    end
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
    creep = (time_constant_s=300, fraction=0.15)
    thermal = (time_constant_s=25, power_weights=fill(1 / 17^2, 17^2),
        opd_per_power=fill(1e4, 128, 128))
    combined = measure(O.advance_response!, O.prepare_dm_response(dm; options..., creep, thermal))
    println((; static, fast, combined))
end

naomi()
subaru_stroke()
subaru_memory()
dm277_cooling()
timing()
