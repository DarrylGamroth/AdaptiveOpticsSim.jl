include("../push_pull.jl")
include("../operator_calibration.jl")
OperatorCalibrationTests.exercise(Array, CPUBackend())
include("../calibration_measurement.jl")
test_calibration_measurement(CPUBackend())

mutable struct CalibrationContractWFS{M<:AbstractMatrix,V<:AbstractVector}
    projection::M
    measurement::V
end

function calibration_contract_wfs(tel::Telescope; rows::Int=8)
    T = eltype(pupil_reflectivity(tel))
    resolution = tel.params.resolution
    projection = Matrix{T}(undef, rows, resolution * resolution)
    @inbounds for column in axes(projection, 2)
        for row in axes(projection, 1)
            projection[row, column] = (
                sinpi(T(row * column) / T(rows + 1)) +
                cospi(T((row + 2) * (column + 1)) /
                    T(resolution * resolution + 1))
            ) / T(rows)
        end
    end
    return CalibrationContractWFS(projection, zeros(T, rows))
end

calibration_contract_measurement(wfs::CalibrationContractWFS; kind=:phase) =
    WFSMeasurement(wfs.measurement; units=:metre, kind=kind)

calibration_contract_callback(wfs::CalibrationContractWFS) =
    (measurement, pupil) -> mul!(measurement_storage(measurement),
        wfs.projection, vec(pupil.opd))

@testset "Modal bases and fitting" begin
    tel = Telescope(resolution=16, diameter=8.0, central_obstruction=0.0)
    dm = DeformableMirror(tel; n_act=2, influence_width=0.4)
    basis = @inferred modal_basis(dm, tel; n_modes=2)
    basis_without_projector = @inferred modal_basis(
        dm, tel; n_modes=2, projector=false)
    @test typeof(basis_without_projector) === typeof(basis)
    @test basis_without_projector.projector === nothing
    @test !isdefined(AdaptiveOpticsSim, :KLDMModes)
    @test !isdefined(Calibration, :KLDMModes)
    @test !isdefined(AdaptiveOpticsSim, :KLBasis)
    @test !isdefined(Calibration, :KLBasis)
    @test !isdefined(AdaptiveOpticsSim, :KLHHtPSD)
    @test !isdefined(Calibration, :KLHHtPSD)
    @test !isdefined(AdaptiveOpticsSim, :kl_modal_basis)
    @test !isdefined(Calibration, :kl_modal_basis)
    @test !isdefined(AdaptiveOpticsSim, :fitting_error)
    @test !isdefined(Calibration, :fitting_error)
    @test parentmodule(KarhunenLoeveBasis) === AOCModalBases
    @test size(basis.M2C, 2) == 2
    sampled_influences = Matrix(sampled_influence_matrix(dm))
    direct_plan = AdaptiveOpticsCalibration.prepare(
        AOCModalBases.InfluenceFunctionEigenbasis(),
        AOCModalBases.SampledInfluenceBasisSpecification(
            size(sampled_influences, 1),
            size(sampled_influences, 2),
            2,
            vec(pupil_mask(tel)),
            eltype(sampled_influences),
        ),
    )
    direct_basis = AdaptiveOpticsCalibration.process(direct_plan, sampled_influences)
    direct_m2c = AOCModalBases.modal_to_command(direct_basis)
    direct_sampled_modes = AOCModalBases.sampled_modes(direct_basis)
    for mode in 1:2
        sign = dot(
            @view(basis.M2C[:, mode]),
            @view(direct_m2c[:, mode]),
        ) < 0 ? -1 : 1
        @test @view(basis.M2C[:, mode]) ≈
            sign .* (@view direct_m2c[:, mode])
        @test @view(basis.basis[:, mode]) ≈
            sign .* (@view direct_sampled_modes[:, mode])
    end
    opd = rand(16, 16)
    fitting_plan = AdaptiveOpticsCalibration.prepare(
        AOCModalBases.ModalFitting(),
        AOCModalBases.ModalFittingSpecification(
            size(opd, 1),
            size(opd, 2),
            size(basis.basis, 2),
            eltype(opd),
        ),
    )
    fitting = AdaptiveOpticsCalibration.process(
        fitting_plan,
        AOCModalBases.ModalFittingInputs(opd, basis.projector, basis.basis),
    )
    @test size(AOCModalBases.residual_opd(fitting)) == size(opd)
    @test size(AOCModalBases.fitted_opd(fitting)) == size(opd)
    @test size(AOCModalBases.input_opd(fitting)) == size(opd)

    atm = KolmogorovAtmosphere(tel; r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0)
    atmospheric_basis = modal_basis(
        dm,
        tel;
        n_modes=2,
        projector=true,
        method=KarhunenLoeveBasis(),
        atm=atm,
    )
    @test size(atmospheric_basis.M2C, 2) == 2
    @test size(atmospheric_basis.basis, 2) == 2
    sampled_influences = sampled_influence_matrix(dm)
    @test atmospheric_basis.basis ≈
        sampled_influences * atmospheric_basis.M2C atol=2e-12
    support = vec(Array(pupil_mask(tel)))
    @test atmospheric_basis.basis[support, :]' *
          atmospheric_basis.basis[support, :] / count(support) ≈
        Matrix{Float64}(I, 2, 2) atol=2e-12
    @test maximum(abs, atmospheric_basis.basis[.!support, :]) == 0
    expected_atmospheric_projector =
        atmospheric_basis.basis' * Diagonal(Float64.(support)) / count(support)
    @test atmospheric_basis.projector ≈ expected_atmospheric_projector atol=2e-14
    @test maximum(abs, atmospheric_basis.projector[:, .!support]) == 0
    pupil_opd = randn(length(support))
    exterior_changed_opd = copy(pupil_opd)
    exterior_changed_opd[.!support] .= 1e6
    @test atmospheric_basis.projector * exterior_changed_opd ≈
        atmospheric_basis.projector * pupil_opd atol=2e-12

    default_atmospheric_basis = @inferred modal_basis(
        dm,
        tel;
        method=KarhunenLoeveBasis(),
        atm=atm,
    )
    @test size(default_atmospheric_basis.M2C, 2) ==
        size(sampled_influences, 2) - 1

    sampling_m = tel.aperture.sampling_m[1]
    covariance = projected_atmospheric_opd_covariance(
        Matrix(sampled_influences),
        support,
        tel.params.resolution,
        sampling_m,
        atm,
    )
    @test covariance ≈ covariance' atol=2e-28
    @test minimum(eigvals(Symmetric(covariance))) >= -1e-25
    coordinate_scaling = Diagonal(range(0.5, 1.5; length=size(sampled_influences, 2)))
    scaled_covariance = projected_atmospheric_opd_covariance(
        Matrix(sampled_influences) * coordinate_scaling,
        support,
        tel.params.resolution,
        sampling_m,
        atm,
    )
    @test scaled_covariance ≈ coordinate_scaling' * covariance *
        coordinate_scaling rtol=2e-12 atol=2e-28
    outside_changed = Matrix(sampled_influences)
    outside_changed[.!support, :] .= 100
    @test projected_atmospheric_opd_covariance(
        outside_changed,
        support,
        tel.params.resolution,
        sampling_m,
        atm,
    ) ≈ covariance rtol=2e-12 atol=2e-28

    oracle_resolution = 2
    oracle_sampling_m = 0.7
    oracle_influences = [
        1.0 0.2
        -0.3 0.7
        0.4 -0.5
        0.8 0.1
    ]
    oracle_support = trues(4)
    oracle_telescope = Telescope(
        resolution=oracle_resolution,
        diameter=oracle_resolution * oracle_sampling_m,
        central_obstruction=0.0,
    )
    oracle_atmosphere = KolmogorovAtmosphere(
        oracle_telescope;
        r0=0.31,
        reference_wavelength_m=632.8e-9,
        L0=18.0,
    )
    oracle_covariance = projected_atmospheric_opd_covariance(
        oracle_influences,
        oracle_support,
        oracle_resolution,
        oracle_sampling_m,
        oracle_atmosphere,
    )
    spectral_resolution = 2 * oracle_resolution
    frequency_step = 1 / (spectral_resolution * oracle_sampling_m)
    frequencies = [0.0, frequency_step, 2 * frequency_step, -frequency_step]
    direct_covariance = zeros(2, 2)
    for frequency_column in 1:spectral_resolution,
        frequency_row in 1:spectral_resolution
        fx = frequencies[frequency_row]
        fy = frequencies[frequency_column]
        radial_frequency_squared = fx^2 + fy^2
        phase_psd = 0.023 * 0.31^(-5 / 3) *
                    (radial_frequency_squared + 18.0^(-2))^(-11 / 6)
        opd_psd = phase_psd * (632.8e-9 / (2π))^2
        transformed = zeros(ComplexF64, 2)
        for corrector in 1:2, column in 1:oracle_resolution,
            row in 1:oracle_resolution
            sample = (column - 1) * oracle_resolution + row
            phase = -2π * ((frequency_row - 1) * (row - 1) +
                              (frequency_column - 1) * (column - 1)) /
                    spectral_resolution
            transformed[corrector] +=
                oracle_influences[sample, corrector] * cis(phase) / 4
        end
        direct_covariance .+=
            real.(conj.(transformed) * transpose(transformed)) .* opd_psd .* frequency_step^2
    end
    @test oracle_covariance ≈ direct_covariance rtol=3e-14 atol=1e-30
    doubled_wavelength_atmosphere = KolmogorovAtmosphere(
        tel;
        r0=0.2,
        reference_wavelength_m=2 * TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0,
    )
    doubled_wavelength_covariance = projected_atmospheric_opd_covariance(
        Matrix(sampled_influences),
        support,
        tel.params.resolution,
        sampling_m,
        doubled_wavelength_atmosphere,
    )
    @test doubled_wavelength_covariance ≈ 4 .* covariance rtol=2e-12 atol=2e-28

    telescope_f32 = Telescope(
        resolution=8,
        diameter=8.0f0,
        central_obstruction=0.0f0,
        T=Float32,
    )
    dm_f32 = DeformableMirror(
        telescope_f32;
        n_act=2,
        influence_width=0.4f0,
        T=Float32,
    )
    atmosphere_f32 = KolmogorovAtmosphere(
        telescope_f32;
        r0=0.2f0,
        reference_wavelength_m=Float32(TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M),
        L0=25.0f0,
    )
    atmospheric_basis_f32 = @inferred modal_basis(
        dm_f32,
        telescope_f32;
        n_modes=2,
        projector=false,
        method=KarhunenLoeveBasis(),
        atm=atmosphere_f32,
    )
    @test eltype(atmospheric_basis_f32.M2C) === Float32
    @test eltype(atmospheric_basis_f32.basis) === Float32
end

@testset "Tiled influence Gram preserves the retained subspace" begin
    tel = Telescope(resolution=32, diameter=8.0, central_obstruction=0.0)
    dm = DeformableMirror(tel; n_act=2, influence_width=0.4)
    basis = modal_basis(dm, tel; n_modes=2, projector=false)
    sampled_influences = Matrix(sampled_influence_matrix(dm))
    direct_plan = AdaptiveOpticsCalibration.prepare(
        AOCModalBases.InfluenceFunctionEigenbasis(),
        AOCModalBases.SampledInfluenceBasisSpecification(
            size(sampled_influences)..., 3, vec(pupil_mask(tel)), Float64))
    direct_basis = AdaptiveOpticsCalibration.process(direct_plan, sampled_influences)
    direct_m2c = AOCModalBases.modal_to_command(direct_basis)
    # The two-axis symmetric mirror has a repeated second eigenvalue.
    # A two-mode selection splits this cluster, so compare the full
    # eigenspace as well as the individual eigen-equations and OPD.
    values = AOCModalBases.gram_eigenvalues(direct_basis)
    @test values[2] ≈ values[3]
    complete = modal_basis(dm, tel; n_modes=3, projector=false)
    @test complete.M2C * complete.M2C' ≈ direct_m2c * direct_m2c' atol=2e-12
    for selected in (basis, complete)
        V = selected.M2C
        @test V' * V ≈ I atol=2e-12
        @test sampled_influences' * sampled_influences * V ≈
            V * Diagonal(values[1:size(V, 2)]) atol=2e-12
        samples = sampled_influences * V
        @test selected.basis ≈ samples .- mean(samples[vec(pupil_mask(tel)), :]; dims=1) atol=2e-12
    end
end

@testset "Mis-registration identification" begin
    tel = Telescope(resolution=8, diameter=8.0, central_obstruction=0.0)
    dm = DeformableMirror(tel; n_act=2, influence_width=0.4)
    wfs = calibration_contract_wfs(tel)
    measurement = calibration_contract_measurement(wfs)
    measure_callback = calibration_contract_callback(wfs)
    fixture = TOML.parsefile(joinpath(@__DIR__, "..", "fixtures",
        "aos_s6_misregistration_cpu.toml"))
    # The frozen responses depend on the orientation of both probe commands.
    M2C = reshape(Float64.(fixture["case"]["modal_to_command"]),
        length(dm.state.coefs), fixture["case"]["mode_count"])
    @test M2C' * M2C ≈ I atol=2e-14
    fields = collect(Calibration.MISREG_FIELDS)
    meta, meta_fd, meta_ad = mktempdir() do root
        cd(root) do
            @test isempty(readdir())
            local_meta = Calibration.compute_meta_sensitivity_matrix(
                measure_callback, tel, dm, measurement, M2C;
                n_mis_reg=2)
            local_fd = Calibration.compute_meta_sensitivity_matrix(
                measure_callback, tel, dm, measurement, M2C;
                n_mis_reg=length(fields), field_order=fields,
                sensitivity=:finite_difference)
            local_ad = Calibration.compute_meta_sensitivity_matrix(
                measure_callback, tel, dm, measurement, M2C;
                n_mis_reg=length(fields), field_order=fields)
            @test isempty(readdir())
            return local_meta, local_fd, local_ad
        end
    end
    meta_specification = AOCMisregistration.MetaSensitivityEstimateSpecification(
        meta.D0,
        meta.J,
        collect(meta.field_order),
        collect(meta.field_units),
    )
    meta_plan = AdaptiveOpticsCalibration.prepare(
        AOCMisregistration.MetaSensitivityEstimate(), meta_specification)
    meta_result = AdaptiveOpticsCalibration.process(meta_plan,
        AOCMisregistration.MetaSensitivityEstimateInputs(meta.D0))
    @test AOCMisregistration.parameter_offsets(meta_result) ≈ zeros(2)

    @test meta_ad.field_order == Tuple(fields)
    @test isapprox(meta_ad.D0, meta_fd.D0; rtol=1e-12, atol=1e-12)
    @test isapprox(meta_ad.J, meta_fd.J; rtol=2e-3, atol=1e-9)

    @testset "Frozen S6 CPU source characterization" begin
        @test fixture["schema"] == "test.adaptive-optics-sim/misregistration-cpu/1"
        @test fixture["source_revision"] ==
            "7071c4eb61bf691ef845721fec141a38d0906873"
        @test fixture["source_paths"] == [
            "src/calibration/misregistration_identification.jl",
            "src/calibration/ad_sensitivities.jl",
        ]
        @test fixture["source_test_path"] ==
            "test/testsets/calibration_workflows.jl"
        @test fixture["float_type"] == "Float64"
        @test fixture["storage_order"] == "column-major"
        @test fixture["wfs_response_unit"] == "m OPD"

        fixture_matrix(name) = begin
            matrix = fixture["matrices"][name]
            @test matrix["unit"] in ("m OPD", "m OPD per field unit")
            reshape(Float64.(matrix["values"]), Tuple(Int.(matrix["shape"])))
        end

        @test Symbol.(fixture["field_order"]) == fields
        @test fixture["field_units"] == Dict(
            "shift_x" => "DM actuator-coordinate convention",
            "shift_y" => "DM actuator-coordinate convention",
            "rotation_deg" => "degree",
            "radial_scaling" => "dimensionless",
            "tangential_scaling" => "dimensionless",
        )

        d0 = fixture_matrix("D0")
        j_ad = fixture_matrix("J_ad")
        j_fd = fixture_matrix("J_finite_difference")
        d_observed = fixture_matrix("D_observed")
        @test meta_ad.D0 ≈ d0 rtol=1e-12 atol=1e-22
        @test meta_fd.D0 ≈ d0 rtol=1e-12 atol=1e-22
        # AD differentiates the mirror. The WFS directional difference uses
        # h = √ε, so BLAS rounding in the two responses scales as ε/h.
        directional_rtol = sqrt(eps(Float64))
        @test meta_ad.J ≈ j_ad rtol=directional_rtol atol=1e-22
        @test meta_fd.J ≈ j_fd rtol=1e-12 atol=1e-22
        @test meta_ad.field_units == Tuple([
            fixture["field_units"][field] for field in fixture["field_order"]
        ])

        observed = fixture["observed_misregistration"]
        observed_misregistration = Misregistration(
            shift_x=observed["shift_x"],
            shift_y=observed["shift_y"],
            rotation_deg=observed["rotation_deg"],
            radial_scaling=observed["radial_scaling"],
            tangential_scaling=observed["tangential_scaling"],
        )
        observed_dm = DeformableMirror(tel; topology=topology(dm),
            influence_model=influence_model(dm),
            misregistration=observed_misregistration)
        observed_matrix = interaction_matrix(measure_callback, observed_dm, measurement,
            PupilFunction(tel), M2C;
            amplitude=fixture["calibration_amplitude"])
        @test observed_matrix.matrix ≈ d_observed rtol=1e-12 atol=1e-22

        # Finite differences also subtract nearby WFS responses, with larger
        # steps per field. Inversion can amplify either derivative error by κ(J).
        fd_step = minimum(abs(misregistration_component(meta_fd.epsilon, field))
            for field in fields)
        fd_rtol = eps(Float64) / fd_step
        for (name, source_meta, frozen_J, derivative_rtol) in (
                ("ad", meta_ad, j_ad, directional_rtol),
                ("finite_difference", meta_fd, j_fd, fd_rtol)),
                replay in (true, false)
            # Replay all stored inputs at the original tolerance, then check
            # the complete live measurement and inversion on this CPU.
            J = replay ? frozen_J : source_meta.J
            baseline = replay ? d0 : source_meta.D0
            observed_slopes = replay ? d_observed : observed_matrix.matrix
            wfs_rtol = replay ? 0.0 : derivative_rtol
            inverse = fixture["inverse"]
            diagnostics = fixture["inverse_diagnostics"][name]
            inverse_rtol = wfs_rtol * diagnostics["condition_number"]
            singular_values = svdvals(J)
            @test isapprox(singular_values, diagnostics["singular_values"];
                rtol=max(1e-12, wfs_rtol), atol=1e-22)
            specification = AOCMisregistration.MetaSensitivityEstimateSpecification(
                baseline,
                J,
                collect(source_meta.field_order),
                collect(source_meta.field_units),
            )
            plan = AdaptiveOpticsCalibration.prepare(
                AOCMisregistration.MetaSensitivityEstimate(), specification)
            result = AdaptiveOpticsCalibration.process(plan,
                AOCMisregistration.MetaSensitivityEstimateInputs(observed_slopes))
            @test plan.inverse_method isa AOCReconstructors.TSVDInverse
            @test nameof(typeof(plan.inverse_method)) ==
                Symbol(inverse["method"])
            @test plan.inverse_method.rtol == inverse["rtol"]
            @test plan.inverse_method.atol == inverse["atol"]
            @test plan.inverse_method.n_trunc == inverse["n_trunc"]
            @test AOCMisregistration.effective_rank(result) ==
                diagnostics["effective_rank"]
            @test isapprox(AOCMisregistration.condition_number(result),
                diagnostics["condition_number"]; rtol=max(sqrt(eps(Float64)), inverse_rtol))

            delta = AOCMisregistration.parameter_offsets(result)
            expected_delta = fixture["unrounded_delta"][name]["values"]
            @test delta ≈ expected_delta rtol=max(1e-12, inverse_rtol) atol=1e-15

            estimated = Misregistration()
            for (index, field) in enumerate(source_meta.field_order)
                legacy_delta = round(delta[index]; digits=3)
                estimated = Calibration.update_misregistration(
                    estimated,
                    field,
                    misregistration_component(estimated, field) + legacy_delta,
                )
            end
            expected = fixture["legacy_estimated_offsets"][name]
            for field in fields
                @test misregistration_component(estimated, field) ==
                    expected[String(field)]
            end
        end

        @testset "explicit one-step zero-point reacquisition composition" begin
            initial_specification =
                AOCMisregistration.MetaSensitivityEstimateSpecification(
                    meta_ad.D0,
                    meta_ad.J,
                    collect(meta_ad.field_order),
                    collect(meta_ad.field_units),
                )
            initial_plan = AdaptiveOpticsCalibration.prepare(
                AOCMisregistration.MetaSensitivityEstimate(), initial_specification)
            initial_result = AdaptiveOpticsCalibration.process(initial_plan,
                AOCMisregistration.MetaSensitivityEstimateInputs(
                    observed_matrix.matrix))
            initial_offsets = AOCMisregistration.parameter_offsets(initial_result)

            updated_zero = Misregistration()
            for (index, field) in enumerate(meta_ad.field_order)
                legacy_offset = round(initial_offsets[index]; digits=3)
                updated_zero = Calibration.update_misregistration(
                    updated_zero,
                    field,
                    misregistration_component(updated_zero, field) + legacy_offset,
                )
            end

            reacquired_meta = Calibration.compute_meta_sensitivity_matrix(
                measure_callback, tel, dm, measurement, M2C;
                misregistration_zero=updated_zero,
                n_mis_reg=length(fields),
                field_order=fields,
                sensitivity=:ad,
            )
            reacquired_specification =
                AOCMisregistration.MetaSensitivityEstimateSpecification(
                    reacquired_meta.D0,
                    reacquired_meta.J,
                    collect(reacquired_meta.field_order),
                    collect(reacquired_meta.field_units),
                )
            reacquired_plan = AdaptiveOpticsCalibration.prepare(
                AOCMisregistration.MetaSensitivityEstimate(), reacquired_specification)
            reacquired_result = AdaptiveOpticsCalibration.process(reacquired_plan,
                AOCMisregistration.MetaSensitivityEstimateInputs(
                    observed_matrix.matrix))
            reacquired_offsets =
                AOCMisregistration.parameter_offsets(reacquired_result)

            @test reacquired_meta.field_order == meta_ad.field_order
            @test reacquired_meta.field_units == meta_ad.field_units
            @test reacquired_meta.D0 != meta_ad.D0
            @test all(isfinite, reacquired_offsets)
            @test norm(observed_matrix.matrix - reacquired_meta.D0) <
                  norm(observed_matrix.matrix - meta_ad.D0)
        end
    end

    mktempdir() do root
        cache_path = joinpath(root, "meta-sensitivity.bin")
        @test_throws MethodError Calibration.compute_meta_sensitivity_matrix(
            measure_callback, tel, dm, measurement, M2C;
            n_mis_reg=2,
            cache_path=cache_path)
        @test !isdefined(Calibration, :SPRINT)
        @test !isdefined(Calibration, :estimate_misregistration)
        @test !isdefined(Calibration, :estimate!)
        @test !isdefined(Calibration, :compute_meta_sensitivity_matrix_ad_probe)
        @test !ispath(cache_path)
        @test isempty(readdir(root))
    end

    sampled_topology = SampledActuatorTopology(actuator_coordinates(dm)[:, 1:2])
    measured_dm = DeformableMirror(tel; topology=sampled_topology,
        influence_model=MeasuredInfluenceFunctions(Array(dm.state.modes[:, 1:2])))
    @test_throws UnsupportedAlgorithm Calibration.compute_meta_sensitivity_matrix(
        measure_callback, tel, measured_dm, measurement, M2C; n_mis_reg=2)
end

@testset "Calibration workflow contracts" begin
    tel = Telescope(resolution=8, diameter=8.0, central_obstruction=0.0)
    pupil = PupilFunction(tel)
    src = Source(band=:I, magnitude=0.0)
    atm = KolmogorovAtmosphere(tel; r0=0.2,
        reference_wavelength_m=TEST_ATMOSPHERE_REFERENCE_WAVELENGTH_M,
        L0=25.0)
    dm = DeformableMirror(tel; n_act=2, influence_width=0.4)
    wfs = calibration_contract_wfs(tel)
    measurement = calibration_contract_measurement(wfs)
    measure_callback = calibration_contract_callback(wfs)
    det = Detector(noise=NoiseNone(), exposure_duration=1.0, qe=1.0, binning=1)

    basis = modal_basis(dm, tel; n_modes=2)
    assert_modal_basis_contract(basis, length(dm.state.coefs), 2)

    imat = interaction_matrix(measure_callback, dm, measurement, pupil;
        amplitude=0.1)
    assert_interaction_matrix_contract(imat, length(measurement_storage(measurement)),
        length(dm.state.coefs), 0.1)

    imat_basis = interaction_matrix(measure_callback, dm, measurement, pupil, basis.M2C;
        amplitude=0.1)
    assert_interaction_matrix_contract(imat_basis,
        length(measurement_storage(measurement)), size(basis.M2C, 2), 0.1)

    aliased_commands = reshape(dm.state.coefs, :, 1)
    coefficients_before_alias_rejection = copy(dm.state.coefs)
    @test_throws InvalidConfiguration interaction_matrix(measure_callback, dm,
        measurement, pupil, aliased_commands; amplitude=0.1)
    @test dm.state.coefs == coefficients_before_alias_rejection

    specification = AOCReconstructors.ReconstructorSpecification(
        size(imat.matrix, 1), size(imat.matrix, 2), eltype(imat.matrix))
    inverse_plan = AdaptiveOpticsCalibration.prepare(
        AOCReconstructors.TSVDInverse(rtol=sqrt(eps(eltype(imat.matrix)))),
        specification)
    inverse_product = AdaptiveOpticsCalibration.process(
        inverse_plan, AOCReconstructors.SVDReconstructorInputs(imat.matrix))
    @test size(AOCReconstructors.reconstructor(inverse_product)) ==
        reverse(size(imat.matrix))
    @test length(AOCReconstructors.singular_values(inverse_product)) ==
        min(size(imat.matrix)...)
    @test AOCReconstructors.effective_rank(inverse_product) >= 0
    @test AOCReconstructors.truncation_count(inverse_product) == 0
    truncated_plan = AdaptiveOpticsCalibration.prepare(
        AOCReconstructors.TSVDInverse(
            rtol=sqrt(eps(eltype(imat.matrix))), n_trunc=1),
        specification)
    truncated_product = AdaptiveOpticsCalibration.process(
        truncated_plan, AOCReconstructors.SVDReconstructorInputs(imat.matrix))
    @test AOCReconstructors.truncation_count(truncated_product) == 1
    default_basis = modal_basis(dm, tel; n_modes=2)
    assert_modal_basis_contract(default_basis, length(dm.state.coefs), 2)
    default_imat = interaction_matrix(measure_callback, dm, measurement, pupil,
        default_basis.M2C;
        amplitude=0.1)
    assert_interaction_matrix_contract(
        default_imat, length(measurement_storage(measurement)),
        size(default_basis.M2C, 2), 0.1)
    basis_imat = interaction_matrix(measure_callback, dm, measurement, pupil,
        basis.M2C; amplitude=0.1)
    assert_interaction_matrix_contract(
        basis_imat, length(measurement_storage(measurement)),
        size(basis.M2C, 2), 0.1)
    @test basis_imat.matrix == imat_basis.matrix

    @test measurement_metadata(measurement).kind === :phase
    @test measurement_units(measurement) === :metre
    slope_measurement = WFSMeasurement(similar(wfs.measurement);
        units=:radian, kind=:shack_hartmann_slopes)
    slope_callback = (product, input) -> begin
        mul!(measurement_storage(product), wfs.projection, vec(input.opd))
        measurement_storage(product) ./= input.metadata.sampling[1]
        return product
    end
    slope_imat = interaction_matrix(slope_callback, dm, slope_measurement, pupil,
        basis.M2C; amplitude=0.1)
    @test measurement_metadata(slope_measurement).kind ===
        :shack_hartmann_slopes
    @test measurement_units(slope_measurement) === :radian
    @test slope_imat.matrix ≈
        imat_basis.matrix ./ pupil.metadata.sampling[1]

    out = similar(imat_basis.matrix)
    @test interaction_matrix!(measure_callback, out, dm, measurement, pupil,
        basis.M2C; amplitude=0.1).matrix === out
    @test out == imat_basis.matrix
    @test_throws DimensionMismatchError interaction_matrix!(measure_callback,
        zeros(size(out, 1) - 1, size(out, 2)), dm, measurement, pupil,
        basis.M2C; amplitude=0.1)
    @test_throws InvalidConfiguration interaction_matrix!(measure_callback,
        zeros(Float32, size(out)), dm, measurement, pupil,
        basis.M2C; amplitude=0.1)
    image_measurement = WFSMeasurement(zeros(2, 2);
        units=:electron_count, kind=:detector_image)
    @test_throws InvalidConfiguration interaction_matrix(measure_callback, dm,
        image_measurement, pupil; amplitude=0.1)
    scalar_measurement = WFSMeasurement(Ref(0.0);
        units=:electron_count, kind=:total_signal)
    @test_throws InvalidConfiguration interaction_matrix(measure_callback, dm,
        scalar_measurement, pupil; amplitude=0.1)

    saved_coefs = copy(dm.state.coefs)
    saved_surface = copy(dm.state.opd)
    saved_actuator_coefs = copy(dm.state.actuator_coefs)
    saved_opd = copy(pupil.opd)
    aliased_out = fill(-1.0, size(out))
    aliased_measurement = WFSMeasurement(@view(aliased_out[:, 1]);
        units=:metre, kind=:phase)
    alias_calls = Ref(0)
    alias_callback = (product, input) -> begin
        alias_calls[] += 1
        mul!(measurement_storage(product), wfs.projection, vec(input.opd))
    end
    @test_throws InvalidConfiguration interaction_matrix!(alias_callback, aliased_out, dm,
        aliased_measurement, pupil, basis.M2C;
        amplitude=0.1)
    @test alias_calls[] == 0
    @test all(==(-1.0), aliased_out)
    @test dm.state.coefs == saved_coefs
    @test dm.state.opd == saved_surface
    @test dm.state.actuator_coefs == saved_actuator_coefs
    @test pupil.opd == saved_opd

    pupil_backed_measurement = WFSMeasurement(vec(pupil.opd);
        units=:metre, kind=:phase)
    @test_throws InvalidConfiguration interaction_matrix(alias_callback, dm,
        pupil_backed_measurement, pupil; amplitude=0.1)
    @test alias_calls[] == 0
    @test dm.state.coefs == saved_coefs
    @test dm.state.opd == saved_surface
    @test dm.state.actuator_coefs == saved_actuator_coefs
    @test pupil.opd == saved_opd

    aliased_commands = @view aliased_out[1:length(dm.state.coefs),
        1:size(basis.M2C, 2)]
    @test_throws InvalidConfiguration interaction_matrix!(alias_callback, aliased_out, dm,
        measurement, pupil, aliased_commands; amplitude=0.1)
    @test alias_calls[] == 0
    @test all(==(-1.0), aliased_out)
    @test dm.state.coefs == saved_coefs
    @test pupil.opd == saved_opd
    failing_callback = (product, input) -> begin
        fill!(measurement_storage(product), 1.0)
        fill!(input.opd, 2.0)
        error("intentional measurement failure")
    end
    @test_throws ErrorException interaction_matrix!(failing_callback, out, dm, measurement,
        pupil, basis.M2C; amplitude=0.1)
    @test dm.state.coefs == saved_coefs
    @test dm.state.opd == saved_surface
    @test dm.state.actuator_coefs == saved_actuator_coefs
    @test pupil.opd == saved_opd

    fill!(measurement_storage(measurement), -7.0)
    meta = Calibration.compute_meta_sensitivity_matrix(
        measure_callback, tel, dm, measurement, basis.M2C[:, 1:2];
        n_mis_reg=2)
    @test all(==(-7.0), measurement_storage(measurement))
    assert_meta_sensitivity_contract(meta, 2)

    meta_specification = AOCMisregistration.MetaSensitivityEstimateSpecification(
        meta.D0, meta.J, collect(meta.field_order), collect(meta.field_units))
    meta_plan = AdaptiveOpticsCalibration.prepare(
        AOCMisregistration.MetaSensitivityEstimate(), meta_specification)
    meta_result = AdaptiveOpticsCalibration.process(meta_plan,
        AOCMisregistration.MetaSensitivityEstimateInputs(meta.D0))
    @test AOCMisregistration.parameter_offsets(meta_result) ≈ zeros(2)

    diversity = fill(eltype(pupil.opd)(1e-9), size(pupil.opd))
    lift_basis = basis_from_m2c(dm, tel, basis.M2C)
    lift_forward = prepare_lift_forward_model(tel, src, lift_basis,
        diversity;
        diversity_opd=diversity, focal_resolution=8)
    psf_in = reference_direct_image(tel, src; zero_padding=1)
    lift_observation = LiFTObservation(lift_forward, copy(psf_in))
    lift_specification = AOCPhaseRetrieval.LiFTSpecification(lift_forward,
        lift_observation)
    lift_plan = AdaptiveOpticsCalibration.prepare(
        AOCPhaseRetrieval.LiFT(iterations=2, mode_indices=1:2,
            jacobian_method=AOCPhaseRetrieval.LiFTNumericalJacobian(),
            check_convergence=false), lift_specification)
    lift_result = AdaptiveOpticsCalibration.allocate_result(lift_plan)
    lift_workspace = AdaptiveOpticsCalibration.allocate_workspace(lift_plan)
    AdaptiveOpticsCalibration.process!(lift_result, lift_workspace, lift_plan,
        AOCPhaseRetrieval.LiFTInputs(lift_observation.values))
    coeffs = AOCPhaseRetrieval.lift_coefficients(lift_result)
    @test length(coeffs) == 2
    @test lift_result.diagnostics.residual_norm >= 0
end
