# Run with the paired environment in docs/backend-validation-guide.md.
include("matrix_free_tomography.jl")
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors
const TM = S.Tomography
const R = C.Reconstructors
const IM = C.InteractionMatrices
const PR = C.PhaseRetrieval

function measure_case(label, build, apply, sync; retained, scratch, reference, diagnostics=(;))
    apply()
    sync()
    println((; label, build_us=median_us(build, sync, 3), apply_us=median_us(apply, sync, 7),
        host_bytes=@allocated(apply()), retained, scratch, reference, diagnostics...))
end

function benchmark(device, backend, builder, sync)
    println("Backend ", backend)
    dm = TomographyDMParams(heights_m=[0.0], pitch_m=[0.5], cross_coupling=0.2,
        n_actuators=[4], valid_actuators=trues(4, 4))
    mask = BitMatrix([(i-12.5)^2 + (j-12.5)^2 < 144 for i in 1:24, j in 1:24])
    mirror() = TM.masked_influence(dm, mask; build_backend=builder)
    A = mirror()
    dense = TM.influence_functions(dm; resolution=24)[vec(mask), :]
    b = device(sin.(collect(1.0:size(A, 1)) ./ 13))
    fit() = C.prepare(R.IterativeFit(rtol=1e-8, max_iterations=80), (mirror(), b))
    p = fit()
    w, out = C.allocate_workspace(p), C.allocate_result(p)
    step() = C.process!(out, w, p, b)
    step()
    rel = norm(Array(out.commands) - dense \ Array(b)) / norm(dense \ Array(b))
    @assert rel < 1e-5
    geometry_bytes = sizeof(A.cx) + sizeof(A.cy) + sizeof(A.rows)
    measure_case(:mirror, fit, step, sync; retained=geometry_bytes,
        scratch=sum(sizeof, w), reference=2sizeof(dense),
        diagnostics=(; rel, out.iterations, out.relative_residual))

    amplitudes = fill(0.1, 31)
    batch = IM.HadamardPushPull(amplitudes)
    spec = IM.ResponseSpecification(256)
    decoder() = C.prepare(IM.PairwiseDecode(batch), (spec, b))
    dec = decoder()
    # Generate a complete synthetic exposure at a time, including a common bias.
    samples = device(collect(1.0:256))
    read!(dest, k) = (dest .= 3 .+ sin.(samples .* k))
    decode() = C.process(dec, read!)
    raw = [3 + sin(i*k) for k in 1:64, i in 1:256]
    @assert Array(decode().matrix) ≈ C.process(C.prepare(batch, spec), raw).matrix
    measure_case(:pairs, decoder, decode, sync; retained=sizeof(dec.scales) +
        sizeof(dec.batch.amplitudes) + sizeof(dec.batch.reciprocal_scales),
        scratch=2sizeof(samples), reference=sizeof(raw))

    tel = Telescope(; resolution=16, diameter=8, T=Float64, backend)
    mirror_dm = DeformableMirror(tel; n_act=4, influence_width=0.4, T=Float64)
    atm = S.Atmospheres.KolmogorovAtmosphere(tel; r0=0.2, L0=25.0,
        reference_wavelength_m=500e-9, T=Float64)
    n = length(mirror_dm.state.coefs)
    seed = device([sin(0.713*i*j) + cos(i + 0.412*j) for i in 1:n, j in 1:6])
    partial() = S.Calibration.partial_kl_basis(mirror_dm, tel, atm, seed;
        n_modes=2, rtol=1e-5, max_iterations=80)
    kl = partial()
    lazy = kl.synthesis
    sampled = S.Calibration.modal_basis(mirror_dm, tel; n_modes=2, projector=false,
        method=C.ModalBases.KarhunenLoeveBasis(), atm)
    U, V = Array(sampled.basis), Array(kl.modal_to_command)
    D = Array(S.Optics.materialize_influence_matrix(mirror_dm))
    residual = norm((I - U * pinv(U)) * (D * V)) / norm(D * V)
    @assert residual < 1e-3
    coeff = device([1.0, -0.5])
    sw, result = C.allocate_workspace(lazy), C.allocate_result(lazy)
    measure_case(:kl, partial, () -> C.process!(result, sw, lazy, coeff), sync;
        retained=sizeof(V), scratch=sum(sizeof, sw), reference=sizeof(U) + sizeof(V),
        diagnostics=(; residual, kl.iterations))

    args = scenario(4)
    for radial_samples in (0, 4097)
        plan() = TM.prepare_tomographic_reconstruction(args...; rtol=1e-8,
            max_iterations=160, build_backend=builder, radial_samples).plan
        t = plan()
        slopes = device(sin.(collect(1.0:length(t.variance)) ./ 3))
        tw, tr = C.allocate_workspace(t), C.allocate_result(t)
        apply() = C.process!(tr, tw, t, slopes)
        apply()
        @assert tr.relative_residual <= t.rtol
        measure_case(:covariance, plan, apply, sync; retained=sizeof(t.table),
            scratch=sum(sizeof, tw), reference=0,
            diagnostics=(; radial_samples, tr.iterations, tr.relative_residual))
    end

    src = Source(band=:I, magnitude=0, T=Float64)
    basis = reshape([sin(i/11) + cos(i/5) for i in 1:768], 16, 16, 3)
    forward = prepare_lift_forward_model(tel, src, device(basis), device(zeros(16, 16));
        diversity_opd=device(5e-8 .* basis[:, :, 3]), focal_resolution=16)
    model = LiFTForwardModel(forward)
    image = PR.allocate_photon_rate(model)
    PR.predict_photon_rate!(image, model, PR.allocate_model_workspace(model),
        device([2e-10, -1e-10, 0.0]))
    variance = fill!(similar(image), maximum(image)^2)
    x0 = device(zeros(3))
    lift() = S.WavefrontSensors.prepare_lift_step(forward, x0, [2, 1], variance;
        rtol=1e-8, max_iterations=20)
    l = lift()
    lw, lr = C.allocate_workspace(l), C.allocate_result(l)
    measure_case(:lift, lift, () -> C.process!(lr, lw, l, image), sync;
        retained=sizeof(l.weights) + sizeof(l.prediction) + sizeof(l.coefficients) + sizeof(l.indices),
        scratch=sizeof(lw.column) + sizeof(lw.rhs) + sum(sizeof, lw.solve),
        reference=4sizeof(image))
    @assert lr.relative_residual <= 1e-8

    X = Matrix{Float64}(I, n, 3)
    X[:, 1] .*= 2
    target = copy(D)
    target[:, 1] .*= 1.1
    commands, responses = device(X), device(target * X)
    hybrid() = S.Calibration.prepare_influence_correction(mirror_dm, commands, responses;
        rtol=1e-8, max_rank=1)
    h = hybrid()
    hw, hy = C.allocate_workspace(h), C.allocate_result(h)
    x = device(sin.(collect(1.0:n)))
    predict() = C.process!(hy, hw, h, x)
    @assert Array(predict()) ≈ target * Array(x)
    measure_case(:hybrid, hybrid, predict, sync; retained=sizeof(h.left) + sizeof(h.right),
        scratch=sum(sizeof, hw), reference=sizeof(D))
end

BLAS.set_num_threads(1)
benchmark(Array, S.Backends.CPUBackend(), S.Calibration.NativeBuildBackend(), () -> nothing)
if ARGS == ["cuda"]
    import CUDA
    CUDA.functional() || error("CUDA hardware required")
    CUDA.allowscalar(false)
    benchmark(CUDA.CuArray, S.Backends.CUDABackend(),
        S.Calibration.GPUArrayBuildBackend(S.Backends.CUDABackendTag), CUDA.synchronize)
end
