# Run against a paired AOC checkout with its benchmark directory present.
using LinearAlgebra, Statistics
import AdaptiveOpticsSim as S
import AdaptiveOpticsCalibration as C
using AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.WavefrontSensors
include(joinpath(pkgdir(C), "benchmark", "nonlinear_calibration.jl"))
include(joinpath(@__DIR__, "..", "test", "bounded_optics.jl"))

function optics(device, backend, sync)
    println(backend)
    W = S.WavefrontSensors
    PR = C.PhaseRetrieval
    tel = Telescope(; resolution=16, diameter=8, T=Float64, backend)
    src = Source(; band=:I, magnitude=0, T=Float64)
    B = reshape([sin(i/11) + cos(i/5) for i in 1:768], 16, 16, 3)
    forward = prepare_lift_forward_model(tel, src, device(B), device(zeros(16, 16));
        diversity_opd=device(5e-8 .* B[:, :, 3]), focal_resolution=16, zero_padding=2)
    model = LiFTForwardModel(forward)
    rate = PR.allocate_photon_rate(model)
    truth = device([4e-9, -2e-9, 0.0])
    PR.predict_photon_rate!(rate, model, PR.allocate_model_workspace(model), truth)
    variance = fill!(similar(rate), maximum(rate)^2)
    start = device(zeros(3))
    function lift()
        p = W.prepare_directional_lift(forward, start, [2, 1], variance;
            rtol=1e-9, max_iterations=12, step_atol=1e-14, outer_iterations=10)
        return C.allocate_result(p), C.allocate_workspace(p), p
    end
    result, work, plan = lift()
    solve() = C.process!(result, work, plan, rate)
    error = norm(solve().coefficients - truth)
    @assert error < 2e-14
    measure(:nonlinear, lift, solve, sync; error, result.iterations, result.inner_iterations,
        result.weighted_residual, result.relative_normal_residual,
        dense_jacobians=2*length(rate)*2*sizeof(Float64))
    modes = device([sin(i*j/4) for i in 1:16, j in 1:2])
    channels() = map(λ -> BoundedOpticsTests.channel(device, Float64, λ), (600e-9, 820e-9))
    build() = S.Optics.prepare_directional_response(channels(), modes)
    op = build()
    q, y = device([1.0, -0.4]), device(zeros(60))
    G = vcat(map(o -> Array(S.Optics.linearize(o, modes).response), channels())...)
    ref = vcat(real.(G), imag.(G))*Array(q)
    error = norm(Array(mul!(y, op, q))-ref)/norm(ref)
    @assert error < 1e-10
    measure(:field, build, () -> mul!(y, op, q), sync; error, dense_bytes=sizeof(G))
    cube = [sin(i+j*k) for i in 1:9, j in 1:9, k in 1:64]
    args = (; grid_shape=(9, 9), sample_origin=(1., 1.), sample_pitch=(1., 1.),
        pupil_resolution=64, actuator_pitch_pupil_radius=0.25, command_indices=1:64,
        opd_scale_m=1e-6, reference_command_m=-1e-6)
    x, dest = device(sin.(collect(1.0:64))), device(zeros(4096))
    measured() = S.Optics.prepare_measured_influences(cube, x; args...)
    dense() = device(Float64.(S.Optics.resample_measured_influences(cube; args...)))
    M, D = measured(), dense()
    ref_dm = D*x
    error = norm(mul!(dest, M, x) - ref_dm)/norm(ref_dm)
    @assert error < 1e-6
    measure(:measured, measured, () -> mul!(dest, M, x), sync; error,
        retained=sum(sizeof, (M.samples, M.columns, M.rows)),
        scratch=sum(sizeof, (M.source, M.intermediate)))
    measure(:dense, dense, () -> mul!(dest, D, x), sync; retained=sizeof(D))

    atm = S.Atmospheres.KolmogorovAtmosphere(tel; r0=0.2, L0=25., reference_wavelength_m=5e-7)
    dm = DeformableMirror(tel; n_act=2, influence_width=0.4, T=Float64)
    seed = device(Matrix{Float64}(I, 4, 3))
    for block_size in (1, 2)
        kl = () -> S.Calibration.partial_kl_basis(dm, tel, atm, seed;
            n_modes=2, rtol=1e-8, max_iterations=10, block_size)
        basis = kl()
        input = device([1., -2.])
        out = C.allocate_result(basis.synthesis)
        w = C.allocate_workspace(basis.synthesis)
        measure(:kl, kl, () -> C.process!(out, w, basis.synthesis, input), sync;
            block_size, basis.relative_residual, fft_bytes=32^2*16*block_size)
    end
    for compact in (false, true)
        make = () -> S.Atmospheres.InfinitePhaseScreen(tel; r0=0.2,
            reference_wavelength_m=5e-7, screen_resolution=17, stencil_size=19, compact)
        screen = make()
        rng = S.runtime_rng(301)
        S.Atmospheres.ensure_initialized!(screen, rng)
        boundary = screen.state.column_positive.operator
        bytes = 4sum(sizeof(getfield(boundary, f)) for f in fieldnames(typeof(boundary))
            if getfield(boundary, f) isa AbstractArray)
        measure(:screen, make, () -> S.Atmospheres._apply_integer_shift_x!(screen, 1, rng),
            sync; compact, bytes)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    optics(Array, S.Backends.CPUBackend(), () -> nothing)
    if ARGS == ["cuda"]
        import CUDA
        CUDA.allowscalar(false)
        optics(CUDA.CuArray, S.Backends.CUDABackend(), CUDA.synchronize)
    end
end
