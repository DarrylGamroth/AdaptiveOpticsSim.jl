module SimulatorReviewTests

using Test, LinearAlgebra
import AdaptiveOpticsSim as S
const O = S.Optics
const D = S.Detectors
const W = S.WavefrontSensors
const K = S.Calibration

function exercise(device, backend)
    @testset "Zernike ordering and high orders" begin
        tel = O.Telescope(; resolution=32, diameter=8., T=Float64, backend)
        x = [(2i - 33) / 32 for i in 1:32]
        mask = Array(O.pupil_mask(tel))
        X, Y = repeat(x, 1, 32), repeat(x', 32, 1)
        reference = (ones(32, 32), X, Y, @.(2 * (X^2 + Y^2) - 1),
            2 .* X .* Y, X.^2 .- Y.^2)
        for (ids, indexing) in ((Int32[1, 3, 2, 5, 4, 6], :sequential),
                               (Int32.(1:6), :noll))
            basis = O.ZernikeOpticBasis(ids; indexing, normalize_modes=false)
            sampled = Array(O.ModalControllableOptic(tel, basis).state.modes)
            op = O.prepare_zernike_map(tel, basis; cached=[4])
            for j in eachindex(reference)
                expected = vec(reference[j] .* mask)
                @test sampled[:, j] ≈ expected atol=2e-13
                out = device(zeros(1024))
                mul!(out, op, device(Float64.(collect(1:6) .== j)))
                @test Array(out) ≈ expected atol=2e-13
            end
        end
        @test O.ZernikeOpticBasis([4, 5]).mode_ids == [4, 5]
        @test O.ZernikeOpticBasis(1:10; indexing=:noll).mode_ids ==
            [1, 3, 2, 5, 4, 6, 8, 9, 7, 10]
        # SPECULA _rnm_jacobi at n=21, |m|=1 exercises the full recurrence.
        @test O.zernike_radial.(21, 1, 0:0.25:1) ≈
            [0., -0.3449510389882562, -0.25209999084472656, -0.19739393039253628, 1.]
        basis = O.ZernikeOpticBasis([232]; normalize_modes=false)
        expected = vec(imag.((X .+ im .* Y).^21) .* mask)
        @test vec(Array(O.ModalControllableOptic(tel, basis).state.modes)) ≈ expected atol=1e-12
        out = device(zeros(1024))
        mul!(out, O.prepare_zernike_map(tel, basis), device([1.]))
        @test Array(out) ≈ expected atol=1e-12
        @test_throws S.InvalidConfiguration O.ZernikeOpticBasis([0])
        @test_throws S.InvalidConfiguration O.ZernikeOpticBasis([1]; indexing=:unknown)
    end
    @testset "Calibration storage" begin
        tel = O.Telescope(; resolution=8, diameter=8., T=Float64, backend)
        dm = O.DeformableMirror(tel; n_act=2, influence_width=0.3)
        pupil = O.PupilFunction(tel)
        m = W.WFSMeasurement(device(zeros(64)); units=:metre, kind=:phase)
        measure!(product, p) = copyto!(W.measurement_storage(product), vec(p.opd))
        commands = reshape(dm.state.opd, 4, 16)
        nominal = repeat(Matrix{Float64}(I, 4, 4), 1, 4)
        copyto!(commands, nominal)
        @test_throws S.InvalidConfiguration K.interaction_matrix(measure!, dm, m, pupil, commands)
        @test Array(commands) == nominal
        dense = O.materialize_influence_matrix(dm)
        d = O.DeformableMirror(tel; n_act=2, influence_model=O.DenseInfluenceMatrix(dense))
        original = Array(d.state.modes)
        @test_throws S.InvalidConfiguration K.interaction_matrix!(
            measure!, d.state.modes, d, m, pupil; amplitude=0.5)
        aliased = W.WFSMeasurement(view(d.state.modes, :, 1); units=:metre, kind=:phase)
        @test_throws S.InvalidConfiguration K.interaction_matrix(measure!, d, aliased, pupil)
        @test_throws S.InvalidConfiguration K.interaction_matrix(
            measure!, dm, m, pupil, reshape(dm.state.separable_x, 4, :))
        @test Array(d.state.modes) == original
        @test Array(K.interaction_matrix(measure!, d, m, pupil).matrix) ≈ original
        @test Array(K.interaction_matrix(measure!, dm, m, pupil, device(nominal)).matrix) ≈
            original * nominal
    end
    @testset "Integer publication" begin
        for (T, U) in ((Float32, UInt32), (Float64, UInt64), (Float32, UInt16))
            bits = 8sizeof(U)
            det = D.Detector(; T, bits, backend, full_well=100, noise=D.NoiseNone())
            frame = D.capture!(det, device(T[0 100; 101 0]))
            @test Array(frame) == U[0 typemax(U); typemax(U) 0]
            edge = T(typemax(U))
            # Multiplying full well by a rounded gain can lose the top code.
            well = T === Float32 ? T(41) : T(49)
            for output_type in (U, T)
                rail = D.Detector(; T, bits, backend, full_well=well, output_type,
                    noise=D.NoiseNone())
                full = Array(D.capture!(rail, device(fill(well, 2, 2))))
                @test eltype(full) == output_type
                @test all(==(output_type(typemax(U))), full)
                cube = device(fill(well, 2, 2, 2))
                @test D._batched_quantization!(rail, cube) === cube
                @test all(==(edge), Array(cube))
            end
            below = bits > precision(T) ? prevfloat(edge) : edge - 1
            dest = device(zeros(U, 1, 3))
            S.Backends.write_integer_output!(dest, device(T[below edge 2edge]))
            @test Array(dest) == U[U(below) typemax(U) typemax(U)]
        end
    end
end

function temporal_capture(device, backend)
    @testset "Global reset generated charge" begin
        for mode in (D.GlobalResetExposure(), D.RollingExposure())
            timing = D.RollingShutter(0.25; row_group_size=2, exposure_mode=mode)
            expected = mode isa D.GlobalResetExposure ? [1., 1., 1.25, 1.25, 1.5] : ones(5)
            for parameters in ((; dark_current=1e4), (; background_flux=1e4),
                    (; background_flux=fill(1e4, 5, 1024)),
                    (; defect_model=D.DarkSignalNonuniformity(fill(1e4, 5, 1024))))
                det = D.Detector(; T=Float32, backend, exposure_duration=1.,
                    noise=D.NoiseNone(), qe=1.,
                    sensor=D.CMOSSensor(timing_model=timing),
                    response_model=D.NullFrameResponse(), parameters...)
                source = D.InPlaceFrameSource((out, t) -> fill!(out, 0f0), (5, 1024))
                y = Array(D.capture!(det, source; rng=S.runtime_rng(31)))
                # At most 3.83 electrons standard error per row mean.
                @test maximum(abs.(vec(sum(y; dims=2)) ./ 1024 .- 1e4 .* expected)) < 30
            end
        end
    end
    @testset "Incremental exposure precision" begin
        for T in (Float32, Float64)
            det = D.Detector(; T, backend, exposure_duration=3600, noise=D.NoiseNone())
            source = device(ones(T, 2, 2))
            D.capture!(det, source; integration_duration=3595)
            @test !D.readout_ready(det)
            @test_throws S.InvalidConfiguration D.capture!(det, source; integration_duration=6)
            @test Array(D.capture!(det, source; integration_duration=5)) == fill(T(3600), 2, 2)
            @test D.readout_ready(det)
        end
    end
end

function mirror_admission()
    @testset "Gaussian mirror admission" begin
        tel = O.Telescope(; resolution=8, diameter=8., T=Float32)
        for width in (-0.3, 0., NaN, Inf, 1e-30, 1e30)
            @test_throws S.InvalidConfiguration O.DeformableMirror(tel; n_act=2,
                T=Float32, influence_width=width)
            @test_throws S.InvalidConfiguration O.DeformableMirror(tel; n_act=2,
                T=Float32, influence_model=O.GaussianInfluenceWidth(width))
        end
        for coupling in (0., 1., -0.3, NaN, Inf, prevfloat(1.))
            @test_throws S.InvalidConfiguration O.DeformableMirror(tel; n_act=2,
                T=Float32, mechanical_coupling=coupling)
            @test_throws S.InvalidConfiguration O.DeformableMirror(tel; n_act=2,
                T=Float32, influence_model=O.GaussianMechanicalCoupling(coupling))
        end
    end
end

end
