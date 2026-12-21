module MatrixFreeLiFTTests

using Test, LinearAlgebra
import AdaptiveOpticsCalibration as C
import AdaptiveOpticsSim as S
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors
const PR = C.PhaseRetrieval

function exercise(storage, backend)
    @testset "Matrix-free physical LiFT $T padding $zero_padding" for T in (Float32, Float64),
            zero_padding in (1, 2)
        src = Source(; band=:I, magnitude=0, T)
        tel = Telescope(; resolution=8, diameter=8, T, backend)
        basis = reshape(T[sin(i/11) + cos(i/5) for i in 1:192], 8, 8, 3)
        diversity = T(5e-8) .* basis[:, :, 3]
        forward = prepare_lift_forward_model(tel, src, storage(basis), storage(zeros(T, 8, 8));
            diversity_opd=storage(diversity), focal_resolution=8, zero_padding)
        model = LiFTForwardModel(forward)
        scratch = PR.allocate_model_workspace(model)
        x = storage(zeros(T, 3))
        image = PR.allocate_photon_rate(model)
        PR.predict_photon_rate!(image, model, scratch, x)
        base = Array(image)
        modes = [2, 1]
        J = storage(zeros(T, 64, 2))
        PR.analytic_photon_rate_jacobian!(J, model, scratch, x, modes)
        delta = T[2e-10, -1e-10, 0]
        PR.predict_photon_rate!(image, model, scratch, storage(delta))
        rhs = vec(Array(image) - base)
        @test rhs ≈ Array(J) * delta[modes] rtol=0.03
        scale = maximum(base)
        sigma = scale .* reshape(T.(range(1, 2; length=64)), 8, 8)
        expected = (Array(J) ./ vec(sigma)) \ (rhs ./ vec(sigma))
        rtol = T === Float32 ? 5f-5 : 1e-10
        plan = S.WavefrontSensors.prepare_lift_step(forward, x, modes, storage(sigma.^2);
            rtol, max_iterations=12)
        WFS = S.WavefrontSensors
        sampled, _ = WFS._freeze_derivative(forward, x, modes)
        V = T[0 1 0; 0 0 1; 1 0 0]
        lazy = C.prepare(C.ModalBases.ModalSynthesis(), (storage(reshape(basis, 64, 3)*V'), storage(V)))
        forward = prepare_lift_forward_model(tel, src, lazy, storage(zeros(T, 8, 8));
            diversity_opd=storage(diversity), focal_resolution=8, zero_padding)
        lazy_model = LiFTForwardModel(forward)
        lazy_J = similar(J)
        lazy_work = PR.allocate_model_workspace(lazy_model)
        @test_throws S.InvalidConfiguration PR.predict_photon_rate!(image, lazy_model,
            lazy_work, lazy_work.modal.unit)
        PR.analytic_photon_rate_jacobian!(lazy_J, lazy_model,
            lazy_work, x, modes)
        @test Array(lazy_J) ≈ Array(J) rtol=rtol
        step = WFS.prepare_lift_step(forward, x, modes, storage(sigma.^2);
            rtol, max_iterations=16, directional=true)
        fast = C.process(step, image)
        nonlinear = WFS.prepare_directional_lift(forward, x, modes, storage(sigma.^2);
            rtol, max_iterations=16, step_atol=T(1e-13), outer_iterations=8)
        estimate = C.process(nonlinear, image)
        @test Array(estimate.coefficients) ≈ delta atol=T(3e-13)
        @test estimate.relative_normal_residual <= rtol
        @test estimate.iterations >= 2
        if storage === Array
            dense = C.prepare(PR.LiFT(iterations=4, mode_indices=modes,
                weighting=PR.LiFTVarianceMapWeighting(sigma.^2),
                solve_mode=PR.LiFTSolveQR(), check_convergence=false,
                model_scaling=PR.LiFTPhysicalRatePreservation()),
                PR.LiFTSpecification(model, PR.LiFTPhotonRate()))
            reference = C.process(dense, PR.LiFTInputs(image))
            @test PR.lift_coefficients(reference) ≈ estimate.coefficients[modes] atol=T(3e-13)
        end
        @test C.process!(estimate, nonlinear, storage(base)) === estimate
        @test iszero(norm(estimate.coefficients))
        @test Array(fast.commands) ≈ expected rtol=5rtol
        @test fast.relative_residual <= rtol
        frozen, prediction = WFS._freeze_derivative(forward, x, modes)
        @test Array(prediction) ≈ base
        for kind in (Val(:field), Val(:rate))
            op = WFS._fourier_map(frozen, kind)
            q = T[-0.4, 0.7]
            v = T.(sin.(1:size(op, 1)))
            fwd = Array(mul!(storage(similar(v)), op, storage(q)))
            reverse = Array(mul!(storage(similar(q)), op', storage(v)))
            sampled_op = WFS._fourier_map(sampled, kind)
            @test fwd ≈ Array(mul!(storage(similar(v)), sampled_op, storage(q))) rtol=5rtol
            @test reverse ≈ Array(mul!(storage(similar(q)), sampled_op', storage(v))) rtol=5rtol
            @test abs(dot(fwd, v) - dot(q, reverse)) <= 10rtol * norm(fwd) * norm(v)
            if kind == Val(:rate)
                @test fwd ≈ Array(J) * q rtol=5rtol
            else
                # Compare the field derivative with two independent propagations.
                h = T === Float32 ? T(2e-9) : T(1e-11)
                dx = T[q[2], q[1], 0]
                plus = first(WFS._freeze_derivative(forward, storage(h .* dx), modes))
                minus = first(WFS._freeze_derivative(forward, storage(-h .* dx), modes))
                diff = vec((Array(plus.focal) - Array(minus.focal)) / (2h))
                @test fwd ≈ vcat(real.(diff), imag.(diff)) rtol=(T === Float32 ? 1f-3 : 1e-6)
                grid = size(frozen.focal)
                weights = storage(ones(T, grid))
                target = storage(zeros(Complex{T}, grid))
                plan_efc = WFS.prepare_field_control(forward, x, modes, target,
                    weights, storage(ones(T, 2)); regularization=0, rtol, max_iterations=16)
                # A field error along q should be cancelled with the opposite increment.
                n = length(diff)
                error_field = reshape(complex.(fwd[1:n], fwd[n+1:2n]), grid)
                control = C.process(plan_efc, storage(error_field))
                @test Array(control.commands) ≈ -q rtol=10rtol
                # Parseval's identity makes the total power derivative zero
                # on the complete grid for a pure pupil phase perturbation.
                E = vec(Array(frozen.focal))
                field = vcat(real.(E), imag.(E))
                G = hcat([Array(mul!(storage(similar(v)), op, storage(copy(e))))
                    for e in eachcol(Matrix{T}(I, 2, 2))]...)
                if grid == (frozen.padding, frozen.padding)
                    @test norm(G' * field) <= 128eps(T) * norm(G) * norm(field)
                    @test norm(vec(sum(Array(J); dims=1))) <= 128eps(T) * norm(G) * norm(field)
                end
                # A one-sided dark hole has a nonzero, controllable gradient.
                mask = zeros(T, grid)
                mask[:, div(grid[2], 2)+2:end] .= one(T)
                active = findall(!iszero, vcat(vec(mask), vec(mask)))
                expected_field = G[active, :] \ (-field[active])
                dark = WFS.prepare_field_control(forward, x, modes, target,
                    storage(mask), storage(ones(T, 2)); regularization=0, rtol, max_iterations=16)
                trial = C.process(dark, frozen.focal)
                @test Array(trial.commands) ≈ expected_field rtol=10rtol
                @test norm(G[active, :] * Array(trial.commands) + field[active]) < norm(field[active])
                @test C.process(dark, target).iterations == 0
            end
        end
        @test_throws S.InvalidConfiguration WFS.prepare_lift_step(forward, x, [2, 2],
            storage(sigma.^2); rtol, max_iterations=16, directional=true)
        blurred = prepare_lift_forward_model(tel, src, storage(basis), storage(zeros(T, 8, 8));
            diversity_opd=storage(diversity), focal_resolution=8, zero_padding,
            object_kernel=ones(T, 3, 3))
        @test_throws S.UnsupportedAlgorithm WFS.prepare_lift_step(blurred, x, modes,
            storage(sigma.^2); rtol, max_iterations=16, directional=true)
        w = C.allocate_workspace(plan)
        @test size(w.column) == (64, 1)
        result = C.allocate_result(plan)
        C.process!(result, w, plan, image)
        @test Array(result.commands) ≈ expected rtol=5rtol
        @test result.relative_residual <= rtol
        C.process!(result, w, plan, storage(base))
        @test all(iszero, Array(result.commands))
    end
end

end
