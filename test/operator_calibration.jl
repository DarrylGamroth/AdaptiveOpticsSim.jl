module OperatorCalibrationTests

using Test, LinearAlgebra
import AdaptiveOpticsCalibration as C
import AdaptiveOpticsSim as S
import KernelAbstractions as KA
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.Calibration
using AdaptiveOpticsSim.WavefrontSensors: WFSMeasurement, measurement_storage

const PB = C.ProbeBases
const MB = C.ModalBases
const IM = C.InteractionMatrices

function weighted_grid(device, selector)
    @testset "Masked Gaussian fit $T" for T in (Float32, Float64)
        tel = Telescope(resolution=16, diameter=8, central_obstruction=0.2, T=T,
            backend=selector)
        mirror(mis) = DeformableMirror(tel; n_act=3, influence_width=0.4, T=T,
            misregistration=mis)
        dm = mirror(Misregistration(shift_x=0.07, T=T))
        state = dm.state
        backend = S.Backends.compute_device(state.coefs)
        cost(t) = (; setup=0, apply=t, bytes=1, error=0, backend)
        costs = (; native=cost(2), factored=cost(1))
        choice = C.Reconstructors.RepresentationChoice(uses=1, max_bytes=1, max_error=0)
        choose(m) = S.Calibration.prepare_mirror_representation(m, choice, costs)
        @test choose(mirror(Misregistration(rotation_deg=4, T=T))).name == :native
        selected = choose(dm)
        @test selected.name == :factored
        A = selected.product
        m, n = size(A)
        # Independently sample every actuator, including all four corners.
        mask = vec(Array(S.Optics.pupil_mask(tel)))
        coords = state.modes.coordinates_host
        axis = ((1:16) .- 8.5) ./ 8
        D = [mask[i] * exp(-((axis[mod1(i, 16)] - coords[1, k])^2 +
            (axis[cld(i, 16)] - coords[2, k])^2) / (2 * 0.4^2)) for i in 1:m, k in 1:n]
        v = T.(cos.(1:m))
        b = device(v)
        tol = T === Float32 ? 2e-5 : 1e-11
        for k in 1:n
            x = device(T.((1:n) .== k))
            @test Array(mul!(similar(b), A, x)) ≈ D[:, k] rtol=tol
        end
        z = Array(mul!(similar(b, n), A', b))
        @test z ≈ D' * v rtol=tol
        x = T.(sin.(1:n))
        @test dot(Array(mul!(similar(b), A, device(x))), v) ≈ dot(x, z) atol=tol
        W = T.(range(0.5, 1; length=m))
        B = Matrix{T}(I, n, n)
        B[1, end] = T(-0.5)
        B[:, 3] .= 0
        fit(limit) = S.Calibration.prepare_weighted_fit(dm, device(W), device(B);
            representation=(choice, costs), rtol=tol, max_iterations=limit)
        p = fit(50)
        work = C.allocate_workspace(p)
        out = C.allocate_result(p)
        fill!(out.commands, T(9))
        fill!(state.separable_tmp, T(NaN))
        invalid = merge(work, (; forward=(vec(state.separable_x),)))
        saved = copy(state.separable_x)
        @test_throws ArgumentError C.process!(out, invalid, p, b)
        @test state.separable_x == saved
        @test_throws ArgumentError C.process!(out, fit(1), b)
        @test Array(out.commands) == fill(T(9), n)
        G = W .* (D * B)
        ref = B * ((G' * G + I) \ (G' * (W .* v)))
        for sign in (1, -1)
            fill!(out.commands, T(NaN))
            C.process!(out, work, p, device(sign * v))
            @test Array(out.commands) ≈ sign * ref rtol=20tol
        end
        @test all(isnan, Array(state.separable_tmp))
    end
end

function exercise(device, selector)
    weighted_grid(device, selector)
    @testset "Analytic Zernike $T" for T in (Float32, Float64)
        tel = Telescope(resolution=16, diameter=8, central_obstruction=0.2, T=T, backend=selector)
        # SPECULA radial (4,2), without angular or RMS normalization.
        @test [S.Optics._radial_jacobi(r, 4, 2) for r in T[0,0.25,0.5,0.75,1]] ≈
            T[0,-0.171875,-0.5,-0.421875,1]
        for normalize_modes in (false, true)
            basis = ZernikeOpticBasis([1, 3, 5, 6, 9, 12]; scale=-1.5, normalize_modes)
            sampled = ModalControllableOptic(tel, basis; T=T, backend=selector)
            Z = Array(sampled.state.modes)
            x = T[1,-1,2,0.5,0.1,-2]
            y = T[cos(i/7) for i in 1:256]
            for cached in (Int[], [3, 2], collect(1:6))
                z = S.Optics.prepare_zernike_map(tel, basis; cached)
                optic = ModalControllableOptic(tel, z)
                copyto!(optic.state.coefs, x)
                update_surface!(optic)
                @test vec(Array(optic.state.opd)) ≈ Z*x rtol=100eps(T)
                v = device(similar(x))
                @test Array(mul!(v, z', device(y))) ≈ Z'*y rtol=250eps(T)
                @test size(z.cache, 2) == length(cached)
                @test_throws S.InvalidConfiguration mul!(view(z.polar, :, 1), z, v)
            end
            @test_throws S.InvalidConfiguration S.Optics.prepare_zernike_map(tel, basis; cached=[1,1])
            analytic = S.Optics.prepare_zernike_map(tel, basis)
            other = Telescope(resolution=16, diameter=8, central_obstruction=0.5, T=T, backend=selector)
            @test_throws S.InvalidConfiguration ModalControllableOptic(other, analytic)
            src = Source(; band=:I, magnitude=0, T)
            W = S.WavefrontSensors
            coeffs = device(T(1e-8).*x)
            function derivative(b)
                forward = W.prepare_lift_forward_model(tel, src, b, device(zeros(T,16,16));
                    diversity_opd=device(zeros(T,16,16)))
                return W._freeze_derivative(forward, coeffs, [4,2])
            end
            lazy, rate = derivative(analytic)
            dense, expected = derivative(device(reshape(Z, 16, 16, 6)))
            @test Array(rate) ≈ Array(expected) rtol=250eps(T)
            q = device(T[0.4,-0.2])
            field(b) = W._fourier_map(b, Val(:field))
            product(b) = Array(mul!(similar(q, size(field(b), 1)), field(b), q))
            @test product(lazy) ≈ product(dense) rtol=250eps(T)
        end
    end
    @testset "Analytic influence and streamed acquisition ($selector)" begin
        T = Float32
        tel = Telescope(resolution=16, diameter=8, central_obstruction=0.0,
            T=T, backend=selector)
        dm = DeformableMirror(tel; n_act=2, influence_width=0.4, T=T)
        pupil = PupilFunction(tel; T=T)
        M = dm.state.modes
        @test M isa S.Optics.GaussianInfluenceOperator
        m, n = size(M)
        @test n == 4
        D = Array(S.Optics.materialize_influence_matrix(dm))
        x = T[1, 2, -1, 0.5]
        v = T[sin(i / 8) for i in 1:m]
        cmd, samples = device(x), device(v)
        y, z = similar(samples), similar(cmd)
        fill!(y, T(NaN))
        fill!(z, T(NaN))
        @test mul!(y, M, cmd) === y
        @test mul!(z, M', samples) === z
        @test Array(y) ≈ D * x rtol=5f-6
        @test Array(z) ≈ D' * v rtol=5f-6
        @test dot(Array(y), v) ≈ dot(x, Array(z)) atol=1f-5
        mul!(z, M', samples, 2f0, -0.5f0)
        @test Array(z) ≈ 1.5f0 * (D' * v) rtol=5f-6
        @test_throws S.DimensionMismatchError mul!(y, M', samples)
        @test_throws S.InvalidConfiguration mul!(view(samples, 1:n), M', samples)

        gram = C.prepare(MB.InfluenceGram(), M)
        @test Array(C.process(gram, cmd)) ≈ D' * D * x rtol=1f-5
        basis = modal_basis(dm, tel; n_modes=2, projector=false)
        V = Array(basis.M2C)
        @test reshape(Array(basis_from_m2c(dm, tel, basis.M2C)), :, 2) ≈ D * V rtol=1f-5
        atmosphere = S.Atmospheres.KolmogorovAtmosphere(tel; r0=0.2f0, L0=25f0,
            reference_wavelength_m=500f-9, T=T)
        kl = modal_basis(dm, tel; n_modes=2, projector=false, method=MB.KarhunenLoeveBasis(),
            atm=atmosphere)
        @test Array(kl.basis) ≈ D * Array(kl.M2C) rtol=1f-5
        support = vec(Array(S.Optics.pupil_mask(tel)))
        modes = Array(kl.basis)[support, :]
        @test modes' * modes / count(support) ≈ I atol=3f-5
        @test maximum(abs, sum(modes; dims=1)) / count(support) < 2f-5
        block = device(Matrix{T}(I, n, n - 1))
        partial = S.Calibration.partial_kl_basis(dm, tel, atmosphere, block;
            n_modes=2, rtol=2f-4, max_iterations=10)
        approx = D * Array(partial.modal_to_command)
        blocked = S.Calibration.partial_kl_basis(dm, tel, atmosphere, block;
            n_modes=2, rtol=2f-4, max_iterations=10, block_size=2)
        @test blocked.atmospheric_variances ≈ partial.atmospheric_variances rtol=2f-4
        B = D * Array(blocked.modal_to_command)
        @test B * B' ≈ approx * approx' rtol=2f-4
        @test approx[support, :] * approx[support, :]' ≈ modes * modes' rtol=2f-4
        @test Array(C.process(partial.synthesis, device(x[1:2]))) ≈ approx * x[1:2] rtol=1f-5
        @test partial.relative_residual <= 2f-4
        O = C.OpticalGains
        mask = Complex{T}[cis(i*j/7) for i in 1:16, j in 1:16]
        frame = T[1+mod(i+j*j,7) for i in 1:16, j in 1:16]
        sensing = O.GainSensing(1f-9)
        gains = S.Calibration.prepare_spectral_gains(device(mask), partial.synthesis, device(frame);
            block_size=1, cached=[2], method=sensing)
        dense_gains = C.prepare(sensing, O.GainSensingSpecification(mask, reshape(approx,16,16,2), frame))
        @test Array(C.process(gains, O.GainSensingInputs(device(reverse(frame)))).optical_gains) ≈
            C.process(dense_gains, O.GainSensingInputs(reverse(frame))).optical_gains rtol=5f-5
        @test Array(C.process(partial.synthesis', samples)) ≈ approx' * v rtol=5f-5
        src = Source(; band=:I, magnitude=0, T)
        forward(b) = S.WavefrontSensors.prepare_lift_forward_model(tel, src, b,
            device(zeros(T,16,16)); diversity_opd=device(zeros(T,16,16)))
        freeze(b) = S.WavefrontSensors._freeze_derivative(forward(b), device(T[1f-8,-2f-8]), [2,1])
        _, rate = freeze(partial.synthesis)
        _, sampled = freeze(device(reshape(approx, 16, 16, 2)))
        @test Array(rate) ≈ Array(sampled) rtol=1f-5
        synthesis = C.prepare(MB.ModalSynthesis(), (M, basis.M2C))
        @test Array(C.process(synthesis, device(x[1:2]))) ≈ D * V * x[1:2] rtol=1f-5

        measurement = WFSMeasurement(device(fill(-2f0, m)); units=:metre, kind=:phase)
        measure! = (w, p) -> copyto!(measurement_storage(w), vec(p.opd))
        C13 = S.Calibration
        X = device(Matrix(Diagonal(T[4, 3, 2, 1])))
        initial = copy(dm.state.coefs)
        count_pairs = Ref(0)
        function opd!(out, mirror)
            count_pairs[] += 1
            out .= vec(mirror.state.opd) .+ 0.1f0
        end
        action = C13.prepare_influence_correction(opd!, dm, X; rtol=1f-5, max_rank=2)
        @test count_pairs[] == 8
        target_device = device === Array ? nothing : C.KernelExecution(nothing, KA.get_backend(cmd))
        probes = C.prepare(PB.ProbeBlocks(PB.HadamardPushPull(T[4,3,2,1])), target_device)
        generated = C13.prepare_influence_correction(opd!, dm, probes; rtol=1f-5, max_rank=2)
        @test Array(C.process(generated, cmd)) ≈ D * x rtol=1f-5
        @test_throws ErrorException C13.prepare_influence_correction(
            (dest, mirror) -> error("interrupted"), dm, probes; rtol=1f-5, max_rank=2)
        @test Array(C.process(action, cmd)) ≈ D * x rtol=1f-5
        @test_throws ErrorException C13.prepare_influence_correction(
            (dest, mirror) -> error("interrupted"), dm, X; rtol=1f-5, max_rank=2)
        @test Array(dm.state.coefs) == Array(initial)
        @test all(iszero, Array(dm.state.opd))
        transform = device(fill(T(0.3), n))
        whitening = device(ones(T, m))
        weighted = C13.prepare_weighted_fit(dm, whitening, transform; rtol=1f-5, max_iterations=20)
        @test Array(C.process(weighted, samples).commands) ≈
            (D' * D + I / 0.3f0^2) \ (D' * v) rtol=1f-4
        cost(t, b) = (; setup=1, apply=t, bytes=b, error=0, backend=S.Backends.compute_device(X))
        costs = (native=cost(4, 1024), dense=cost(1, sizeof(D)))
        for (budget, name) in ((1024, :native), (sizeof(D), :dense))
            choice = C.Reconstructors.RepresentationChoice(uses=2, max_bytes=budget, max_error=0)
            mirror = C13.prepare_mirror_representation(dm, choice, costs)
            @test mirror.name === name
            @test Array(mul!(y, mirror.product, cmd)) ≈ D * x rtol=1f-5
        end

        # Generate held-out responses by physically shifting a different mirror.
        shifted = DeformableMirror(tel; n_act=2, influence_width=0.4, T=T,
            misregistration=Misregistration(shift_x=0.001, shift_y=-0.002, T=T))
        observed = interaction_matrix(measure!, shifted, measurement, pupil, X; amplitude=1).matrix
        observed!(dest, j) = copyto!(dest, view(observed, :, j))
        args = (; misregistration_zero=Misregistration(T=T),
            epsilon=Misregistration(shift_x=0.003, shift_y=0.003, T=T),
            field_order=(:shift_y, :shift_x), amplitude=1)
        registration = C13.estimate_registration(measure!, observed!, tel, dm, measurement, X; args...)
        @test registration.field_order == args.field_order
        @test C.Misregistration.effective_rank(registration.estimate) == 2
        @test C.Misregistration.parameter_offsets(registration.estimate) ≈ T[-0.002,0.001] rtol=0.02
        @test_throws ErrorException C13.estimate_registration(measure!,
            (dest, j) -> error("lost"), tel, dm, measurement, X; args...)
        @test all(==(-2f0), Array(measurement_storage(measurement)))
        for probe in (PB.ZonalPushPull(T[0.25, 0.5]), PB.HadamardPushPull(T[0.25, 0.5]))
            obs = push_pull_observations(measure!, dm, measurement, pupil, probe, basis)
            expected = C.process(C.prepare(probe), nothing).commands * V' * D'
            @test Array(obs.responses) ≈ expected rtol=1f-5
            streamed = interaction_matrix(measure!, dm, measurement, pupil, probe, basis)
            decoded = interaction_matrix(obs)
            @test Array(streamed.matrix) ≈ Array(decoded.matrix) rtol=1f-5
            @test streamed.status === IM.StructuredValid
            @test decoded.status === IM.StructuredValid
            @test Array(decoded.matrix) ≈ D * V rtol=1f-5
        end
        spec = PB.SpatialSinusoidalSpecification(T[0 0; 0.125 0; 0.25 0; 0.375 0], T[1 0])
        spatial = PB.SpatialSinusoidalPushPull(T[0.25, 0.5];
            normalization=:peak, minimum_sampled_peak=1e-6)
        obs = push_pull_observations(measure!, dm, measurement, pupil, spatial, spec)
        @test Array(interaction_matrix(obs).matrix) ≈
            D * C.prepare(spatial, spec).basis' rtol=1f-5
        fail! = (w, p) -> (fill!(measurement_storage(w), 42f0); error("failed exposure"))
        exposures = Ref(0)
        function interrupted!(w, p)
            exposures[] += 1
            return exposures[] == 2 ? fail!(w, p) : measure!(w, p)
        end
        initial = copy(dm.state.actuator_coefs)
        @test_throws ErrorException interaction_matrix(interrupted!, dm, measurement, pupil,
            PB.HadamardPushPull(T[1, 2]), basis)
        @test exposures[] == 2
        @test Array(dm.state.actuator_coefs) == Array(initial)
        @test all(==(-2f0), Array(measurement_storage(measurement)))
        @test all(iszero, Array(pupil.opd))
        @test all(iszero, Array(dm.state.coefs))
        @test all(iszero, Array(dm.state.opd))
        @test_throws ErrorException push_pull_observations(fail!, dm, measurement, pupil,
            PB.HadamardPushPull(T[1, 2]), basis)
        @test all(==(-2f0), Array(measurement_storage(measurement)))
        @test all(iszero, Array(pupil.opd))
        @test all(iszero, Array(dm.state.coefs))
        @test all(iszero, Array(dm.state.opd))

        @testset "Projected correction from signed optical measurements" begin
            R = C.Reconstructors
            # Unequal amplitudes expose missing demodulation. Mask to the pupil.
            signed = push_pull_observations(measure!, dm, measurement, pupil,
                PB.ZonalPushPull(T[0.25, 0.5, 0.125, 0.375]))
            covariance = Diagonal(T[1 + (i % 5) / 8 for i in 1:m])
            nuisance = ones(T, m, 1)
            B = reshape(T[1, -1, 0, 0], n, 1)
            rtol = T(1e-4)
            inputs = R.ProjectedReconstructorInputs(D, Matrix(covariance), nuisance;
                valid=support, command_modes=B)
            reference = C.process(C.prepare(R.ProjectedReconstructor(; rtol),
                R.ReconstructorSpecification(m, n, T)), inputs)
            disturbed = D * x .+ T(0.3) .+ T(1e-3) .* v
            signal = device(disturbed)
            for folded in (false, true)
                plan = S.Calibration.prepare_projected_reconstruction(signed,
                    covariance, nuisance; valid=support, rtol, folded,
                    calibration_slopes=D * B)
                scratch = C.allocate_workspace(plan)
                inverse = folded ? reference.folded : reference.matrix
                trial = S.Calibration.prepare_projected_reconstruction(M, device(diag(covariance)),
                    device(nuisance), device(Matrix{T}(I, n, n)); valid=device(Vector(support)),
                    folded, rtol, command_modes=device(B))
                @test trial.diagnostics.rank == n
                @test Array(C.process(trial, signal)) ≈ inverse * disturbed rtol=5f-5
                estimate = C.allocate_result(plan)
                @test estimate isa typeof(cmd)
                fill!(estimate, T(NaN))
                @test C.process!(estimate, scratch, plan, signal) === estimate
                @test Array(estimate) ≈ inverse * disturbed rtol=5f-5
                @test Array(C.process(plan, device(v))) ≈ inverse * v rtol=5f-5
                @test norm(Array(C.process(plan, device(nuisance[:, 1])))) < 5f-5
                @test Array(mul!(y, C.reconstructor(plan)', cmd)) ≈ inverse' * x rtol=5f-5
                if folded
                    @test norm(B' * Array(estimate)) < 5f-5
                end

                # Test physical subtraction on a fresh DM disturbance. A folded
                # correction leaves the calibrated command component untouched.
                copyto!(dm.state.coefs, cmd)
                update_surface!(dm)
                measure!(measurement, dm.state)
                slopes = measurement_storage(measurement)
                slopes .+= T(0.3)
                C.process!(estimate, scratch, plan, slopes)
                dm.state.coefs .-= estimate
                update_surface!(dm)
                retained = folded ? B * (B \ x) : zeros(T, n)
                @test vec(Array(dm.state.opd))[support] ≈ (D * retained)[support] atol=5f-5
            end
            fill!(signed.responses, T(NaN))
            @test_throws S.InvalidConfiguration S.Calibration.prepare_projected_reconstruction(
                signed, covariance, nuisance; valid=support, rtol, command_modes=B)
            fill!(dm.state.coefs, zero(T))
            update_surface!(dm)
            fill!(measurement_storage(measurement), -2f0)
        end

        # Simulate a 25% sensor gain error along one normalized pupil direction.
        # Calibrate only that direction, then use a different command and noise.
        direction = normalize(D[:, 1])
        gain = device(direction)
        function biased!(w, p)
            signal = measurement_storage(w)
            copyto!(signal, vec(p.opd))
            projection = dot(gain, signal)
            signal .+= (0.25f0 * projection) .* gain
        end
        observed = push_pull_observations(biased!, dm, measurement, pupil,
            PB.ZonalPushPull(fill(0.125f0, n)))
        measured = interaction_matrix(observed).matrix
        # Local actuator defect plus a separate low-rank optical residual.
        local_map = zeros(T, m, n)
        local_map[1, 2] = 0.03f0
        calibration = Matrix{T}(I, n, n)
        calibration[1, 1] = 2
        target = D + local_map
        target[:, 1] .+= 0.1f0 .* direction
        hybrid = S.Calibration.prepare_influence_correction(dm, device(calibration),
            device(target * calibration); local_correction=device(local_map),
            rtol=1f-5, max_rank=1)
        @test Array(C.process(hybrid, cmd)) ≈ target * x rtol=1f-5
        @test Array(C.process(hybrid', samples)) ≈ target' * v rtol=1f-5
        @test length(C.allocate_workspace(hybrid).rank) == 1
        nominal = pinv(D)
        method = C.Reconstructors.EmpiricalCorrection(rtol=1f-5)
        correction = C.prepare(method, device(nominal))
        fitted = C.process(correction, (measured[:, 1:1], device(Matrix{T}(I, n, 1))))
        truth = D + 0.25f0 .* direction * (direction' * D)
        @test Array(measured) ≈ truth rtol=1f-5
        ideal = pinv(truth)
        noise = 0.001f0 .* v
        held = truth * x + noise
        mul!(z, fitted, device(held))
        @test norm(D * (Array(z) - x)) < norm(D * (nominal * held - x))
        @test Array(z) ≈ ideal * held rtol=1f-5
        mul!(z, fitted, device(noise))
        @test Array(z) ≈ ideal * noise rtol=2f-5

        # Zero-delay integral feedback on an independent static disturbance.
        # With unit calibrated response and gain 1/2 the OPD halves per frame.
        residual = device(x)
        for frame in 1:6
            copyto!(dm.state.coefs, residual)
            update_surface!(dm)
            biased!(measurement, dm.state)
            mul!(z, fitted, measurement_storage(measurement))
            residual .-= 0.5f0 .* z
            @test D * Array(residual) ≈ (0.5f0^frame) .* (D * x) rtol=5f-5
        end
    end
end

end
