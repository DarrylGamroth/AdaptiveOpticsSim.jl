# Synchronized physical counterparts of AOC benchmark/operator_storage.jl.
include("operator_fits.jl")

function physical(device, backend, builder, sync)
    println("Backend ", backend)
    tel = Telescope(; resolution=32, diameter=8.0, T=Float64, backend)
    modes = ZernikeOpticBasis(collect(2:17))
    x = device(sin.(1.0:16))
    y = device(zeros(1024))
    dense() = ModalControllableOptic(tel, modes; backend).state.modes
    Z = dense()
    ref = Z * x
    report(:sampled, dense, () -> mul!(y, Z, x), sync; bytes=sizeof(Z))
    for count in (0, 4, 16)
        build = () -> S.Optics.prepare_zernike_map(tel, modes; cached=1:count)
        a = build()
        apply = () -> mul!(y, a, x)
        error = norm(apply()-ref) / norm(ref)
        @assert error < 1e-10
        report(:zernike, build, apply, sync; cached=count, error,
            bytes=sum(sizeof, (a.polar, a.orders, a.normalization, a.cache)))
    end

    TM = S.Tomography
    method, atm, guides, wfs, _ = scenario(2; rotation=0.0)
    target = TomographyParams(n_fit_src=2, fov_optimization_arcsec=2.0,
        fit_src_height_m=TM.lgs_height_m(guides, atm))
    dm = TomographyDMParams(heights_m=[0.0], pitch_m=[0.5], cross_coupling=0.2,
        n_actuators=[2], valid_actuators=trues(2,2))
    fit = R.IterativeFit(; rtol=1e-9, max_iterations=40)
    reference = nothing
    for fit_action in (:direct, :fused, :fft)
        function build()
            model = TM.prepare_tomographic_reconstruction(method, atm, guides, wfs, target;
                rtol=1e-9, max_iterations=100, build_backend=builder,
                fft_covariance=true, fit_action)
            return TM.prepare_tomographic_commands(model, dm, wfs, fit; build_backend=builder)
        end
        a = build()
        w = TM.allocate_command_workspace(a)
        b = device(sin.(collect(1.0:length(a.permutation))./3))
        apply = () -> TM.tomographic_commands!(w, a, b)
        commands = Array(apply())
        isnothing(reference) && (reference = commands)
        error = norm(commands-reference)/norm(reference)
        @assert error < 2e-6 && w.phase.relative_residual <= 1e-9
        bytes = fit_action === :fft ? sum(sizeof, a.tomography.fit_action) : 0
        report(fit_action, build, apply, sync; error, bytes,
            cross_bytes=sizeof(w.tomography.cross), residual=w.phase.relative_residual)
        if fit_action === :fused
            freeze = () -> TM.materialize_command_matrix(a)
            matrix = freeze()
            ycmd = similar(w.commands)
            product = () -> mul!(ycmd, matrix, b)
            error = norm(Array(product())-reference)/norm(reference)
            @assert error < 2e-6
            report(:commands, freeze, product, sync; error, bytes=sizeof(matrix))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    physical(Array, S.Backends.CPUBackend(), S.Calibration.NativeBuildBackend(), () -> nothing)
    if ARGS == ["cuda"]
        import CUDA
        CUDA.functional() || error("CUDA hardware required")
        CUDA.allowscalar(false)
        builder = S.Calibration.GPUArrayBuildBackend(S.Backends.CUDABackendTag)
        physical(CUDA.CuArray, S.Backends.CUDABackend(), builder, CUDA.synchronize)
    end
end
