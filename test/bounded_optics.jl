module BoundedOpticsTests

using Test, LinearAlgebra
import AdaptiveOpticsCalibration as C
import AdaptiveOpticsSim as S
using AdaptiveOpticsSim.Optics
const O = S.Optics
const F = C.FocalPlaneWavefrontControl
const A = S.Atmospheres

function channel(device, T, wavelength; null=false)
    a = Complex{T}[cis(0.13i + 0.41j) for i in 1:4, j in 1:4]
    grid = device(a)
    pitch = (0.003, 0.002)
    md = OpticalPlaneMetadata(PupilPlane(), grid; coordinate_domain=MetricCoordinates(),
        sampling=pitch, origin=O.centered_grid_origin(size(a), pitch),
        spectral=MonochromaticChannel(wavelength), normalization=DimensionlessNormalization(),
        spatial_measure=CellIntegratedMeasure(), coherence=CoherentFieldCombination())
    f = ElectricField(md, grid)
    relay = O.MatrixFourierPlan(f; dimensions=(3, 5), sampling=(2.3e-5, 4.1e-5))
    mask = O.SampledTransmissionPlan(f, fill(0.7 + 0.3im, 4, 4))
    stop = O.SampledTransmissionPlan(f, fill(0.2 - 0.4im, 4, 4))
    corona = null ? O.PerfectCoronagraphPlan(f, a) :
        O.LyotCoronagraphPlan(relay, fill(0.4 + 0.1im, 3, 5);
            apodizer=mask, lyot_stop=stop, exterior=0.9im)
    train = prepare_optical_train(f, corona, mask, relay)
    return O.prepare_field_response(f, train, O.PhasePerturbation)
end

function exercise(device, backend)
    @testset "Coherent field and intensity $T" for T in (Float32, Float64)
        tol = T === Float32 ? T(1e-4) : T(1e-10)
        modes = device(T[sin(i*j/4) for i in 1:16, j in 1:2])
        channels = map(λ -> channel(device, T, λ), (600e-9, 820e-9))
        dense = map(owner -> O.linearize(owner, modes), channels)
        G = vcat(map(d -> Array(d.response), dense)...)
        E = vcat(map(d -> vec(Array(d.reference.values)), dense)...)
        q = T[-0.5, 0.7]
        for intensity in (true, false)
            op = O.prepare_directional_response(channels, modes; intensity)
            J = intensity ? 2 .* real.(conj.(E) .* G) : vcat(real.(G), imag.(G))
            v = T[cos(i/7) for i in axes(J, 1)]
            y, x = device(similar(v)), device(similar(q))
            @test Array(mul!(y, op, device(q))) ≈ J*q rtol=tol
            @test Array(mul!(x, op', device(v))) ≈ J'*v rtol=tol
            @test abs(dot(Array(y), v) - dot(q, Array(x))) <= tol*norm(v)*norm(J*q)
            @test_throws S.InvalidConfiguration mul!(view(y, 1:2), op', y)
            block = O.prepare_directional_response(channels, modes; intensity, block_size=2)
            X = hcat(q, reverse(q), -q)
            Y = hcat(v, v .* 2, reverse(v))
            @test Array(mul!(device(similar(Y)), block, device(X))) ≈ J*X rtol=tol
            @test Array(mul!(device(similar(X)), block', device(Y))) ≈ J'*Y rtol=tol
        end
        builder() = O.prepare_directional_response(
            map(λ -> channel(device, T, λ), (600e-9, 820e-9)), modes)
        plan = C.prepare(F.DirectionalEFC(; regularization=0, rtol=tol, max_iterations=12),
            (builder, device(zero(E)), device(ones(T, length(E))), device(ones(T, 2))))
        @test Array(C.process(plan, device(G*q)).commands) ≈ -q rtol=10tol
        dark = (channel(device, T, 600e-9; null=true),)
        field = O.prepare_directional_response(dark, modes)
        rate = O.prepare_directional_response(dark, modes; intensity=true)
        @test norm(mul!(similar(modes, 30), field, device(q))) > 0.01
        @test norm(mul!(similar(modes, 15), rate, device(q))) < tol
    end

    @testset "Signed probe stream $T" for T in (Float32, Float64)
        cmd = device(zeros(T, 2))
        baseline = device(T[1, -1])
        pos = device(T[1 0 1; 0 1 2])
        apply!(request) = (cmd .= T(0.75) .* request)
        asfield(v) = complex.(view(v, 1:1), view(v, 2:2))
        truth = Complex{T}(2, 3)
        expose!(out) = (out .= abs2.(truth .+ asfield(cmd .- T(0.75) .* baseline)))
        p = C.prepare(F.PairwiseProbing(), F.ProbeSpecification(1, 3; precision=T))
        source = F.ProbeStream(similar(cmd, 1)) do consume!
            S.Calibration.stream_pairwise!(expose!, apply!, baseline, pos, -pos; samples=1) do j,b,u,v,a,d
                col(x) = reshape(x, 1, 1)
                consume!(F.PairwiseProbeInputs(col(a), col(d),
                    col(asfield(u .- b)), col(asfield(v .- b))))
            end
        end
        @test only(C.process(p, source).field) ≈ truth
        @test cmd == T(0.75) .* baseline
        @test_throws ErrorException S.Calibration.stream_pairwise!(
            (args...) -> error("interrupted"), expose!, apply!, baseline, pos, -pos; samples=1)
        @test cmd == T(0.75) .* baseline
    end

    @testset "Measured mirror $T" for T in (Float32, Float64)
        options = (; grid_shape=(3, 3), sample_origin=(1., 1.), sample_pitch=(1., 1.),
            pupil_resolution=8, actuator_pitch_pupil_radius=1., command_indices=(2, 4, 1, 3),
            opd_scale_m=2e-6, reference_command_m=-1e-6)
        cube = T[sin(i + 2j + 3k) for i in 1:3, j in 1:4, k in 1:4]
        x, v = T[1, 2, -1, 3], T[cos(i/7) for i in 1:64]
        D = T.(O.resample_measured_influences(cube; options...))
        M = O.prepare_measured_influences(cube, device(x); options...)
        y, z = device(similar(v)), device(similar(x))
        @test Array(mul!(y, M, device(x))) ≈ D*x rtol=3e-6
        @test Array(mul!(z, M', device(v))) ≈ D'*v rtol=3e-6
        @test dot(Array(y), v) ≈ dot(x, Array(z)) atol=1000eps(T)
        @test_throws S.InvalidConfiguration mul!(y, M, view(y, 1:4))
        tel = Telescope(; resolution=8, diameter=8, T, backend)
        dm = DeformableMirror(tel; n_act=2, influence_model=O.MeasuredInfluenceFunctions(M), T)
        copyto!(dm.state.coefs, x)
        update_surface!(dm)
        @test vec(Array(dm.state.opd)) ≈ D*x rtol=3e-6
        @test Array(O.materialize_influence_matrix(dm)) ≈ D rtol=3e-6
        @test Array(M) ≈ D rtol=3e-6
        V = hcat(x, reverse(x))
        basis = S.Calibration.basis_from_m2c(dm, tel, device(V))
        @test reshape(Array(basis), :, 2) ≈ D*V rtol=3e-6
        # Correct the measured map from one independently observed actuator.
        correction = device(v)
        function observe!(dest, mirror)
            gain = view(mirror.state.actuator_coefs, 1:1)
            dest .= vec(mirror.state.opd) .+ correction .* gain
        end
        fit = S.Calibration.prepare_influence_correction(observe!, dm,
            device(Matrix{T}(I, 4, 1)); rtol=T(1e-5), max_rank=1)
        @test Array(C.process(fit, device(x))) ≈ D*x + v*x[1] rtol=5e-6
        @test Array(dm.state.coefs) == x
        gram = C.prepare(C.ModalBases.InfluenceGram(), M)
        @test Array(C.process(gram, device(x))) ≈ D'*D*x rtol=5e-6
    end

    @testset "Compact stochastic screen" begin
        tel = Telescope(; resolution=8, diameter=8, T=Float64, backend)
        function trajectory(compact)
            s = A.InfinitePhaseScreen(tel; r0=0.2, reference_wavelength_m=5e-7,
                screen_resolution=9, stencil_size=11, compact)
            rng = S.runtime_rng(301)
            A.ensure_initialized!(s, rng)
            for step in (1, -2)
                A._apply_integer_shift_x!(s, step, rng)
                A._apply_integer_shift_y!(s, -step, rng)
            end
            return s.state
        end
        full, small = trajectory(false), trajectory(true)
        # SPECULA phase covariance at separations 0, 1 and 2 m.
        ref_cov = [269.73228097448305, 244.70621143646503, 209.4265628559268]
        @test Array(A.phase_covariance(device([0., 1., 2.]), 0.2, 25.)) ≈ ref_cov rtol=1e-8
        @test !hasproperty(small.column_positive.operator, :cov_zz)
        @test all(isfinite, small.phase_rad)
        @test norm(small.phase_rad) > 0
        @test Array(full.phase_rad) == Array(small.phase_rad)
        @test Array(full.noise_buffer) == Array(small.noise_buffer)
        for side in (:column_positive, :column_negative, :row_positive, :row_negative)
            op = getproperty(small, side).operator
            ref = getproperty(full, side).operator
            @test Array(op.predictor) == Array(ref.predictor)
            B = Array(op.residual_factor)
            @test B * B' ≈ Array(ref.residual_covariance) rtol=1e-9
        end
    end
end

end
