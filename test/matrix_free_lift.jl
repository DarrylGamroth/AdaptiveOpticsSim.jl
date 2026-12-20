module MatrixFreeLiFTTests

using Test, LinearAlgebra
import AdaptiveOpticsCalibration as C
import AdaptiveOpticsSim as S
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors
const PR = C.PhaseRetrieval

function exercise(storage, backend)
    @testset "Matrix-free physical LiFT $T" for T in (Float32, Float64)
        src = Source(; band=:I, magnitude=0, T)
        tel = Telescope(; resolution=8, diameter=8, T, backend)
        basis = reshape(T[sin(i/11) + cos(i/5) for i in 1:192], 8, 8, 3)
        diversity = T(5e-8) .* basis[:, :, 3]
        forward = prepare_lift_forward_model(tel, src, storage(basis), storage(zeros(T, 8, 8));
            diversity_opd=storage(diversity), focal_resolution=8)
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
