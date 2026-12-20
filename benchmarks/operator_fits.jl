# Use the paired environment in docs/backend-validation-guide.md.
# Pass cuda to repeat on hardware with synchronization after each sample.
include("matrix_free_tomography.jl")
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors
const R = C.Reconstructors
const M = C.Misregistration
const PR = C.PhaseRetrieval

function report(label, build, apply, sync; diagnostics...)
    setup_us = median_us(build, sync, 3)
    apply_us = median_us(apply, sync, 7)
    host_bytes = @allocated apply()
    sync()
    println((; label, setup_us, apply_us, host_bytes, diagnostics...))
end

function corrections(device, sync)
    m, n, rank = 1024, 32, 4
    D = [cos(i*j/13) for i in 1:m, j in 1:n]
    X = Matrix(Diagonal(collect(1.0:n)))
    Y = (D .+ 0.01 .* sin.(D)) * X
    A, x, y = device(D), device(X), device(Y)
    options = (; rtol=1e-10, max_rank=rank)
    batch() = C.prepare(R.EmpiricalCorrection(; options...), A)
    stream() = C.prepare(R.StreamedCorrection(; options...), (A, nothing, x))
    b, s = batch(), stream()
    # Fixture replay and batch reference share y. The reader owns that
    # data and a physical callback can instead acquire a single vector.
    read!(out, j, sign) = (out .= sign .* view(y, :, j))
    cycle() = C.process(s, read!)
    fit() = C.process(b, (x, y))
    q = device(sin.(collect(1.0:n)))
    @assert Array(cycle() * q) ≈ Array(fit() * q)
    report(:batch, batch, fit, sync; response_bytes=sizeof(y))
    report(:stream, stream, cycle, sync; column_bytes=3m*sizeof(Float64),
        factor_bytes=(m+n)*rank*sizeof(Float64), probe_bytes=sizeof(s.commands) +
            sizeof(s.directions) + sizeof(s.weights))
end

function tomography(builder, device, sync)
    args = scenario(4; rotation=0.0)
    reference = nothing
    for (fft, width) in ((false, 1), (true, 1), (true, 4))
        build() = S.Tomography.prepare_tomographic_reconstruction(args...;
            rtol=1e-8, max_iterations=160, build_backend=builder, fft_covariance=fft,
            preconditioner_block=width).plan
        p = build()
        w, r = C.allocate_workspace(p), C.allocate_result(p)
        b = device(sin.(collect(1.0:length(p.variance)) ./ 3))
        apply() = C.process!(r, w, p, b)
        apply()
        reference === nothing && (reference = Array(r.estimate))
        error = norm(Array(r.estimate) - reference) / norm(reference)
        @assert r.relative_residual <= p.rtol && error < 2e-6
        spectrum_bytes = fft ? sizeof(p.spectrum.kernel) + sizeof(p.spectrum.indices) : 0
        buffer_bytes = fft ? sizeof(w.fft.input) + sizeof(w.fft.output) : 0
        block_values = width > 1 ? sizeof(nonzeros(p.block_inverse)) : 0
        report(:covariance, build, apply, sync; fft, width, spectrum_bytes,
            buffer_bytes, block_values, iterations=r.iterations, residual=r.relative_residual, error)
    end
end

function weighted(dm, device, sync)
    D = Array(S.Optics.materialize_influence_matrix(dm))
    m, n = size(D)
    W, B = collect(range(1, 2; length=m)), collect(range(0.5, 1; length=n))
    b = sin.(collect(1.0:m) ./ 13)
    inverse = device(Diagonal(B) * ([Diagonal(W)*D*Diagonal(B); 0.25*I(n)] \
        [Matrix(Diagonal(W)); zeros(n, m)]))
    wgt, transform, rhs = device(W), device(B), device(b)
    build() = S.Calibration.prepare_weighted_fit(dm, wgt, transform;
        rtol=1e-8, max_iterations=80, damping=0.25)
    p = build()
    w, r = C.allocate_workspace(p), C.allocate_result(p)
    apply() = C.process!(r, w, p, rhs)
    apply()
    y = similar(r.commands)
    direct() = mul!(y, inverse, rhs)
    direct()
    @assert isapprox(Array(y), Array(r.commands); rtol=2e-6)
    report(:weighted, build, apply, sync; iterations=r.iterations, residual=r.relative_residual,
        dense_us=median_us(direct, sync, 7), inverse_bytes=sizeof(inverse),
        scratch_bytes=sum(sizeof, w.solve)+sizeof(w.rhs)+sizeof(w.measurements)+sizeof(w.commands))
end

function optics(tel, device, sync)
    src = Source(band=:I, magnitude=0, T=Float64)
    basis = reshape([sin(i/11) + cos(i/5) for i in 1:768], 16, 16, 3)
    forward = prepare_lift_forward_model(tel, src, device(basis), device(zeros(16, 16));
        diversity_opd=device(5e-8 .* basis[:, :, 3]), focal_resolution=16)
    model = LiFTForwardModel(forward)
    image = PR.allocate_photon_rate(model)
    PR.predict_photon_rate!(image, model, PR.allocate_model_workspace(model),
        device([2e-10, -1e-10, 0.0]))
    variance = fill!(similar(image), maximum(image)^2)
    x0, modes = device(zeros(3)), [2, 1]
    ref = nothing
    for directional in (false, true)
        build() = S.WavefrontSensors.prepare_lift_step(forward, x0, modes, variance;
            rtol=1e-8, max_iterations=20, directional)
        p = build()
        w, r = C.allocate_workspace(p), C.allocate_result(p)
        apply() = C.process!(r, w, p, image)
        apply()
        ref === nothing && (ref = Array(r.commands))
        @assert isapprox(ref, Array(r.commands); rtol=1e-6)
        report(:lift, build, apply, sync; directional, iterations=r.iterations,
            residual=r.relative_residual, workspace_us=median_us(() -> C.allocate_workspace(p), sync, 3))
    end
    target = device(zeros(ComplexF64, 32, 32))
    # A phase perturbation cannot change total power on the full FFT
    # grid. Target a one-sided region with a measurable field gradient.
    weights = device([Float64(10 <= i <= 23 && 19 <= j <= 25) for i in 1:32, j in 1:32])
    stroke = device(ones(2))
    build_field() = S.WavefrontSensors.prepare_field_control(forward, x0, modes,
        target, weights, stroke; regularization=1, rtol=1e-8, max_iterations=20)
    efc = build_field()
    ew, er = C.allocate_workspace(efc), C.allocate_result(efc)
    field = first(S.WavefrontSensors._freeze_derivative(forward, x0, modes)).focal
    C.process!(er, ew, efc, field)
    @assert norm(er.commands) > 0
    report(:efc, build_field, () -> C.process!(er, ew, efc, field), sync;
        iterations=er.iterations, residual=er.relative_residual,
        jacobian_bytes=2sizeof(field), fft_bytes=sizeof(ew.fit.response.work.buffer))
    @assert er.relative_residual <= 1e-8
end

function registration(device, sync)
    m, blocks = 256, 16
    J = [sin(i*j/13) for i in 1:m*blocks, j in 1:3]
    b = cos.(collect(1.0:m*blocks) ./ 17)
    data = device(reshape(hcat(J, b), m, blocks, 4))
    build() = C.prepare(M.StreamingRegistration(), (data, m, blocks,
        (:x, :y, :angle), ("m", "m", "degrees")))
    plan = build()
    apply() = C.process(plan, (out, j) -> copyto!(out, view(data, :, j, :)))
    result = apply()
    @assert M.parameter_offsets(result) ≈ J \ b
    report(:registration, build, apply, sync; rank=M.effective_rank(result),
        dense_host_us=median_us(() -> J \ b, () -> nothing, 7),
        stack_bytes=(m+4)*4*sizeof(Float64), full_bytes=sizeof(data))
end

function choice(dm, device, sync)
    A = dm.state.modes
    build() = S.Optics.materialize_influence_matrix(dm)
    D = build()
    x = device(sin.(collect(1.0:size(A, 2))))
    y = similar(x, size(A, 1))
    native() = mul!(y, A, x)
    dense() = mul!(y, D, x)
    a = Array(native())
    error = norm(a - Array(dense())) / norm(a)
    backend = S.Backends.compute_device(x)
    # Budget additional retained array payload above the existing analytic
    # mirror and common application buffers. Exclude allocator/library pools.
    measurements = (native=(; setup=0.0, apply=median_us(native, sync, 21),
            bytes=0, error, backend),
        dense=(; setup=median_us(build, sync, 5), apply=median_us(dense, sync, 21),
            bytes=sizeof(D), error=0.0, backend))
    for uses in (1, 1000)
        method = R.RepresentationChoice(; uses, max_bytes=sizeof(D), max_error=1e-8)
        selected = S.Calibration.prepare_mirror_representation(dm, method, measurements)
        @assert Array(mul!(y, selected.product, x)) ≈ a
        println((; label=:representation, measurements, uses, selected.name))
    end
end

function benchmark(device, backend, builder, sync)
    println("Backend ", backend)
    tel = Telescope(; resolution=16, diameter=8, T=Float64, backend)
    dm = DeformableMirror(tel; n_act=4, influence_width=0.4, T=Float64)
    corrections(device, sync)
    tomography(builder, device, sync)
    weighted(dm, device, sync)
    optics(tel, device, sync)
    registration(device, sync)
    choice(dm, device, sync)
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    benchmark(Array, S.Backends.CPUBackend(), S.Calibration.NativeBuildBackend(), () -> nothing)
    if ARGS == ["cuda"]
        import CUDA
        CUDA.functional() || error("CUDA hardware required")
        CUDA.allowscalar(false)
        gpu = S.Calibration.GPUArrayBuildBackend(S.Backends.CUDABackendTag)
        benchmark(CUDA.CuArray, S.Backends.CUDABackend(), gpu, CUDA.synchronize)
    end
end
