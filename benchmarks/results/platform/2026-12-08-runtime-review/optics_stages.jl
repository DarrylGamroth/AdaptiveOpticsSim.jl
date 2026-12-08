using AdaptiveOpticsSim
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.AlgorithmGraphs
using BenchmarkTools
using LinearAlgebra
using Random
using Statistics
const B = AdaptiveOpticsSim.Backends
const O = AdaptiveOpticsSim.Optics
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)

function measure(label, f)
    f()
    trial = @benchmark $f() samples=150 evals=1 seconds=3
    println(label, " median_us=", median(trial).time / 1000,
            " samples=", length(trial.times), " bytes=", trial.memory,
            " allocs=", trial.allocs)
end

function center_cached!(field, phases)
    @inbounds for j in axes(field, 2), i in axes(field, 1)
        field[i, j] *= phases[i + j - 1]
    end
    return field
end

function fresnel_two_planes!(out, input, spectrum, propagated, transfer, forward, inverse)
    copyto!(spectrum, input)
    B.execute_fft_plan!(spectrum, forward)
    O._complex_hadamard!(B.execution_style(spectrum), spectrum, transfer)
    copyto!(propagated, spectrum)
    B.execute_fft_plan!(propagated, inverse)
    return copyto!(out, propagated)
end

function run_optics(T)
    pupil = PupilFunction(Telescope(resolution=128, diameter=T(6), T=T); T=T)
    src = Source(band=:custom, wavelength=T(800e-9), photon_irradiance=T(2), T=T)
    pupil.opd .= T(1e-7) .* randn(Xoshiro(37), T, size(pupil.opd))
    direct = prepare_direct_imaging(pupil, src; zero_padding=2)
    measure("direct $T", () -> form_direct_image!(direct))
    shift = direct.plan.input_plan.formation.centering_phase_shift
    @assert direct.plan.input_plan.formation.apply_centering_phase
    field = direct.field.values
    phases = [cis(shift * k) for k in 0:(sum(size(field)) - 2)]
    baseline, variant = copy(field), copy(field)
    O.apply_centering_phase!(B.ScalarCPUStyle(), baseline, shift)
    center_cached!(variant, phases)
    @assert reinterpret(UInt8, baseline) == reinterpret(UInt8, variant)
    # Each timed centering call receives the same field. The per-sample copy is untimed.
    for (label, f) in (("center-existing", x -> O.apply_centering_phase!(B.ScalarCPUStyle(), x, shift)),
                       ("center-table", x -> center_cached!(x, phases)))
        trial = @benchmark $f(x) setup=(x=copy($field)) samples=150 evals=1 seconds=3
        println(label, " ", T, " median_us=", median(trial).time / 1000, " samples=",
                length(trial.times), " bytes=", trial.memory, " allocs=", trial.allocs)
    end
    model = FresnelPropagation(direct.field; distance_m=T(25))
    ws = model.workspace
    spectrum, propagated = similar(field), similar(field)
    forward, inverse = B.plan_fft_backend!(spectrum), B.plan_ifft_backend!(propagated)
    two_planes = () -> fresnel_two_planes!(baseline, field, spectrum, propagated,
        model.plan.transfer, forward, inverse)
    single_plane = () -> O.propagate_fresnel_field!(variant, field, ws.scratch,
        model.plan.transfer, ws.fft_plan, ws.ifft_plan)
    two_planes()
    single_plane()
    @assert isapprox(variant, baseline; rtol=32eps(T))
    println("fresnel $T bitwise_equal=", reinterpret(UInt8, baseline) == reinterpret(UInt8, variant))
    measure("fresnel-two-planes $T", two_planes)
    measure("fresnel-single $T", single_plane)
end

for T in (Float32, Float64)
    run_optics(T)
end
