module IterativeTomographyTests

using Test, LinearAlgebra, SparseArrays, TOML
import AdaptiveOpticsCalibration as C
import AdaptiveOpticsSim as S
using AdaptiveOpticsSim.Tomography
const TM = S.Tomography

function geometry(source)
    atmosphere = TomographyAtmosphereParams(
        zenith_angle_deg=source["zenith_angle_deg"],
        layer_altitudes_m=source["layer_altitudes_m"],
        L0=source["L0_m"],
        r0_zenith=source["r0_zenith_m"],
        fractional_cn2=source["fractional_cn2"],
        reference_wavelength_m=500e-9,
        wind_direction_deg=[0.0, 90.0],
        wind_speed=[5.0, 10.0],
    )
    asterism = LGSAsterismParams(
        radius_arcsec=source["lgs_radius_arcsec"],
        wavelength_m=589e-9,
        base_height_m=source["lgs_base_height_m"],
        n_lgs=source["n_lgs"],
    )
    wfs = LGSWFSParams(
        pupil_diameter_m=source["pupil_diameter_m"],
        n_lenslets=source["n_lenslets"],
        n_px=4,
        field_stop_size_arcsec=2.0,
        valid_lenslet_map=trues(2, 2),
        lenslet_grid_rotations_rad=source["lenslet_grid_rotations_rad"],
        lenslet_grid_offsets_fraction=reshape(
            source["lenslet_grid_offsets_fraction"], 2, source["n_lgs"]),
    )
    tomography = TomographyParams(
        n_fit_src=source["n_fit_src"],
        fov_optimization_arcsec=source["fov_optimization_arcsec"],
        fit_src_height_m=source["fit_src_height_m"],
    )
    grid_mask = reshape(Bool.(source["grid_mask"]),
        Tuple(Int.(source["grid_mask_shape"])))
    return (; atmosphere, asterism, wfs, tomography, grid_mask)
end

function exercise(device, build_backend)
    @testset "Finite-height matrix-free reconstruction" begin
        fixture = TOML.parsefile(joinpath(@__DIR__, "fixtures", "aos_s6_von_karman_multisource.toml"))
        (; atmosphere, asterism, wfs, tomography, grid_mask) = geometry(fixture["physical_source"])
        physical = (atmosphere, asterism, wfs, tomography)
        dm = TomographyDMParams(heights_m=[0.0], pitch_m=[0.5], cross_coupling=0.2,
            n_actuators=[2], valid_actuators=trues(2, 2))
        method = ModelBasedTomography()
        dense = build_reconstructor(method, physical..., dm)
        opts = (; build_backend, rtol=1e-9, max_iterations=80)
        prepared = TM.prepare_tomographic_reconstruction(method, physical...; opts...)
        fused = TM.prepare_tomographic_reconstruction(method, physical...; opts..., fit_action=:fused)
        plan = prepared.plan
        @test prepared.grid_mask == dense.grid_mask
        @test issparse(plan.projection)
        @test size(plan.projection) == size(dense.operators.gamma)
        @test Array(plan.variance) ≈ diag(dense.operators.cnz) rtol=1e-11

        # A held-out phase field illuminates the two registered guide pupils.
        P = dense.operators.gamma
        phase = [sin(i / 7) + 0.4 * cos(i / 3) for i in axes(P, 2)]
        signal = P * phase
        @test_throws ArgumentError TM.prepare_tomographic_reconstruction(
            method, physical...; opts..., fft_covariance=true)
        common = copy(fixture["physical_source"])
        common["lenslet_grid_rotations_rad"] = [0.0, 0.0]
        aligned = geometry(common)
        inputs = (method, atmosphere, asterism, aligned.wfs, tomography)
        regular = TM.prepare_tomographic_reconstruction(inputs...; opts..., fft_covariance=true, preconditioner_block=4)
        direct = TM.prepare_tomographic_reconstruction(inputs...; opts...)
        @test_throws ArgumentError TM.prepare_tomographic_reconstruction(inputs...; opts...,
            fft_covariance=true, fit_action=:fft)
        matched = TomographyParams(n_fit_src=2, fov_optimization_arcsec=2.0,
            fit_src_height_m=TM.lgs_height_m(asterism, atmosphere))
        args = (method, atmosphere, asterism, aligned.wfs, matched)
        fft_fit = TM.prepare_tomographic_reconstruction(args...; opts...,
            fft_covariance=true, fit_action=:fft)
        plain = TM.prepare_tomographic_reconstruction(args...; opts...)
        @test Array(C.process(fft_fit.plan, device(signal)).estimate) ≈
            Array(C.process(plain.plan, device(signal)).estimate) rtol=2e-6
        grid_result = C.process(regular.plan, device(signal))
        @test grid_result.relative_residual <= opts.rtol
        @test Array(grid_result.estimate) ≈ Array(C.process(direct.plan, device(signal)).estimate) rtol=2e-6
        fast = TM.prepare_tomographic_reconstruction(method, physical...; opts..., radial_samples=2049)
        estimate = C.process(fast.plan, device(signal))
        @test estimate.relative_residual <= opts.rtol
        @test Array(estimate.estimate) ≈ dense.reconstructor * signal rtol=2e-6
        subset = Bool[1 0 1; 1 0 0; 0 0 0]
        masked = TM.masked_influence(dm, subset; build_backend)
        sampled = TM.influence_functions(dm; resolution=3)[vec(subset), :]
        u, v = [1.0, -0.5, 0.3, 2.0], [0.3, 1.0, -1.5]
        @test Array(mul!(device(zeros(3)), masked, device(u))) ≈ sampled * u
        @test Array(mul!(device(zeros(4)), masked', device(v))) ≈ sampled' * v
        @test_throws S.InvalidConfiguration TM.masked_influence(dm, falses(3, 3))
        @test_throws S.InvalidConfiguration TM.masked_influence(dm, trues(2, 3))
        @test_throws S.InvalidConfiguration TM.masked_influence(dm, subset; sigma1=-1)
        M = TM.masked_influence(dm, prepared.grid_mask; build_backend)
        D = TM.influence_functions(dm; resolution=size(prepared.grid_mask, 1))[vec(prepared.grid_mask), :]
        x = collect(1.0:size(D, 2))
        y = device(zeros(size(D, 1)))
        @test Array(mul!(y, M, device(x))) ≈ D * x
        @test Array(mul!(device(zeros(length(x))), M', y)) ≈ D' * D * x
        for order in (SimulationSlopes(), InterleavedSlopes(), InvertedSlopes())
            reference = assemble_reconstructor_and_fitting(dense, dm; slope_order=order)
            fit = C.Reconstructors.IterativeFit(rtol=1e-9, max_iterations=40)
            action = TM.prepare_tomographic_commands(fused, dm, wfs, fit;
                slope_order=order, build_backend)
            output = action(device(signal))
            work = TM.allocate_command_workspace(action)
            @test_throws S.InvalidConfiguration TM.tomographic_commands!(work, action, work.ordered)
            @test TM.tomographic_commands!(work, action, device(-signal)) === work.commands
            @test Array(work.commands) ≈ -Array(output.commands) rtol=2e-6
            @test Array(TM.tomographic_commands!(work, action, device(signal))) ≈
                reference.matrix * signal rtol=2e-6
            if order isa SimulationSlopes
                matrix = TM.materialize_command_matrix(action)
                @test Array(matrix) * signal ≈ Array(output.commands) rtol=2e-6
            end
            @test output.fit.relative_residual <= 1e-9
            @test Array(output.commands) ≈ reference.matrix * signal rtol=2e-6
        end
        noise = [0.03 * cos(i / 4) for i in axes(P, 1)]
        workspace = C.allocate_workspace(plan)
        result = C.allocate_result(plan)
        @test result.estimate isa typeof(device(signal))
        for b in (signal, noise, signal + noise)
            fill!(result.estimate, NaN)
            C.process!(result, workspace, plan, device(b))
            @test result.relative_residual <= opts.rtol
            @test 0 < result.iterations <= opts.max_iterations
            # The physical λ/2 scaling and all four fit directions matter.
            @test Array(result.estimate) ≈ dense.reconstructor * b rtol=2e-6
        end

        # Use the independently frozen covariance arrays, before λ conversion.
        Cxx = reshape(fixture["cxx"]["values"], 4, 4)
        Cox = reshape(fixture["cox"]["values"], 4, 2, 4)
        average = dropdims(sum(Cox; dims=1); dims=1) / 4
        interaction = [1.0 -1 0 0; 0 0 1 -1; 0 0.5 0.25 0]
        variance = [1.0, 2.0, 3.0]
        b = [0.3, -0.4, 0.5]
        measured = TM.prepare_tomographic_reconstruction(InteractionMatrixTomography(),
            interaction, grid_mask, physical...; opts...,
            noise_model=TM.DiagonalMeasurementNoise(variance))
        grid_mask .= false
        @test count(measured.grid_mask) == 2
        expected = average * interaction' *
            ((interaction * Cxx * interaction' + Diagonal(variance)) \ b)
        observed = C.process(measured.plan, device(b))
        @test Array(observed.estimate) ≈ expected rtol=2e-6
        @test observed.relative_residual <= opts.rtol
        @test_throws S.InvalidConfiguration TM.prepare_tomographic_reconstruction(
            InteractionMatrixTomography(), interaction, grid_mask, physical...; opts...)
    end
end

end
