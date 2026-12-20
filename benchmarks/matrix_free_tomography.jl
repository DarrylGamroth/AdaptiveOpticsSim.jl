# Run in the paired Julia environment from docs/backend-validation-guide.md.
# Pass cuda to add the synchronized GPU measurements.
using LinearAlgebra, SparseArrays
import AdaptiveOpticsCalibration as C
import AdaptiveOpticsSim as S
using AdaptiveOpticsSim.Tomography

function scenario(lenslets; rotation=0.03)
    atm = TomographyAtmosphereParams(zenith_angle_deg=10.0, layer_altitudes_m=[0.0, 1200.0],
        L0=25.0, r0_zenith=0.2, fractional_cn2=[0.4, 0.6], reference_wavelength_m=500e-9,
        wind_direction_deg=[0.0, 90.0], wind_speed=[5.0, 10.0])
    lgs = LGSAsterismParams(radius_arcsec=5.0, wavelength_m=589e-9,
        base_height_m=90_000.0, n_lgs=2)
    wfs = LGSWFSParams(pupil_diameter_m=8.0, n_lenslets=lenslets, n_px=4,
        field_stop_size_arcsec=2.0, valid_lenslet_map=trues(lenslets, lenslets),
        lenslet_grid_rotations_rad=[0.0, rotation],
        lenslet_grid_offsets_fraction=[0.0 0.02; 0.0 -0.01])
    tomo = TomographyParams(n_fit_src=2, fov_optimization_arcsec=2.0,
        fit_src_height_m=120_000.0)
    return (ModelBasedTomography(), atm, lgs, wfs, tomo)
end

function median_us(f, synchronize, samples)
    f()
    synchronize()
    times = zeros(samples)
    for i in eachindex(times)
        t = time_ns()
        f()
        synchronize()
        times[i] = (time_ns() - t) / 1000
    end
    return sort!(times)[cld(samples, 2)]
end

function compare(lenslets, build_backend, device, synchronize, projection_bytes)
    args = scenario(lenslets)
    dm = TomographyDMParams(heights_m=[0.0], pitch_m=[0.5], cross_coupling=0.2,
        n_actuators=[2], valid_actuators=trues(2, 2))
    build() = S.Tomography.prepare_tomographic_reconstruction(args...;
        rtol=1e-8, max_iterations=160, build_backend)
    reference() = build_reconstructor(args..., dm; build_backend=S.Calibration.CPUBuildBackend())
    dense = reference()
    p = build().plan
    g = p.geometry
    operator = device(dense.reconstructor)
    b = device([sin(i / 3) for i in axes(operator, 2)])
    out = C.allocate_result(p)
    w = C.allocate_workspace(p)
    y = similar(out.estimate)
    action!() = C.process!(out, w, p, b)
    apply!() = mul!(y, operator, b)
    action!()
    apply!()
    error = norm(Array(out.estimate) - Array(y)) / norm(Array(y))
    @assert out.relative_residual <= p.rtol && error < 2e-6
    @assert issparse(p.projection)
    plan_bytes = sum(sizeof, (g.guide_coordinates, g.fit_coordinates, g.fractional_cn2,
        p.fit_weights, p.variance, p.inverse_diagonal)) + projection_bytes(p.projection)
    covariance_bytes = sum(A -> length(A) * sizeof(eltype(A)),
        (dense.operators.cxx, dense.operators.cox))
    println((; device, lenslets, measurements=length(b), guide=size(p.projection, 2),
        iterations=out.iterations, residual=out.relative_residual, error,
        plan_bytes, scratch_bytes=sum(sizeof, w), covariance_bytes,
        inverse_bytes=sizeof(operator), prepare_us=median_us(build, synchronize, 5),
        dense_host_prepare_us=median_us(reference, () -> nothing, 5),
        solve_us=median_us(action!, synchronize, 11),
        dense_us=median_us(apply!, synchronize, 101),
        host_allocated_bytes=(@allocated action!())))
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    for n in (2, 4)
        compare(n, S.Calibration.NativeBuildBackend(), Array, () -> nothing,
            P -> sizeof(P.colptr) + sizeof(rowvals(P)) + sizeof(nonzeros(P)))
    end
    if ARGS == ["cuda"]
        import CUDA
        CUDA.functional() || error("CUDA hardware required")
        CUDA.allowscalar(false)
        gpu = S.Calibration.GPUArrayBuildBackend(S.Backends.CUDABackendTag)
        for n in (2, 4)
            compare(n, gpu, CUDA.CuArray, CUDA.synchronize,
                P -> sizeof(P.rowPtr) + sizeof(P.colVal) + sizeof(nonzeros(P)))
        end
    end
end
