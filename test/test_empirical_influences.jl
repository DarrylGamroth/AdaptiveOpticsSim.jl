module EmpiricalInfluenceTests

using Test, LinearAlgebra, SparseArrays
import AdaptiveOpticsSim as AOS
const O = AOS.Optics

# Sum tent functions at the original kernel samples. This reference has no
# footprint bounds or integer anchor in common with the implementation.
function reference(kernel, centers, support)
    function sample(i, j, k)
        support[i, j] || return 0.0
        x, y = centers[:, k]
        return sum(kernel[a, b] * max(0, 1 - abs(i-x-a+2)) * max(0, 1 - abs(j-y-b+3))
            for a in 1:3, b in 1:5)
    end
    return [sample(i, j, k) for (i, j) in Tuple.(vec(CartesianIndices(support))),
        k in axes(centers, 2)]
end

function exercise(T)
    kernel = T[0 0 0.5 0.2 -0.08; 0 0.3 1 0.4 0; -0.2 0 0.25 0.1 0.05]
    centers = [2.25 4.0 0.5 1e30; 2.5 3.0 1.0 -1e30]
    support = trues(4, 4)
    support[2, 3] = false
    C = sparse(T[2 -0.3; -0.6 0; 0 1; 2 3])
    piston = T[0.1, -0.15]
    B = reference(kernel, centers, support)
    expected = B * C + vec(support) * piston'
    @test O.empirical_influence_basis(kernel, centers; support, T) ≈ B rtol=5eps(T)
    @test Matrix(O.prepare_empirical_influences(kernel, centers, C; support, T)) ≈
        B * C rtol=5eps(T)
    M = O.prepare_empirical_influences(kernel, centers, C; support, piston, T)
    fill!(nonzeros(C), NaN)
    fill!(kernel, NaN)
    fill!(piston, NaN)
    fill!(centers, NaN)
    fill!(support, false)
    @test Matrix(M) ≈ expected rtol=5eps(T)
    @test_throws BoundsError M[17, 1]
    command = T[-0.8, 0.3]
    samples = collect(T, -6:9)
    opd = fill(T(NaN), 16)
    back = fill(T(NaN), 2)
    @test mul!(opd, M, command) ≈ expected * command rtol=8eps(T)
    @test mul!(back, M', samples) ≈ expected' * samples rtol=8eps(T)
    @test dot(samples, opd) ≈ dot(back, command) rtol=16eps(T)
    @test mul!(opd, M, command, T(1.5), T(-0.5)) ≈ expected * command rtol=8eps(T)
    @test mul!(back, M', samples, T(2), T(-0.5)) ≈ 1.5 * expected' * samples rtol=8eps(T)
    @test_throws AOS.InvalidConfiguration mul!(opd, M, view(opd, 1:2))
    @test_throws AOS.InvalidConfiguration mul!(view(samples, 1:2), M', samples)
    @test_throws AOS.DimensionMismatchError mul!(opd, M, samples)

    tel = O.Telescope(; resolution=4, diameter=1, T)
    topology = O.SampledActuatorTopology(T[-0.25 0.25; 0 0]; T)
    influence_model = O.MeasuredInfluenceFunctions(M)
    @test_throws AOS.InvalidConfiguration O.DeformableMirror(tel; topology,
        influence_model, misregistration=O.Misregistration(; shift_x=0.1), T)
    actuator_model = O.CompositeDMActuatorModel(O.ActuatorHealthMap(T[1, 0.5]),
        O.ClippedActuators(T(-0.5), T(0.5)))
    dm = O.DeformableMirror(tel; topology, influence_model, T, actuator_model)
    fill!(M.coefficients, NaN)
    @test O.materialize_influence_matrix(dm) ≈ expected rtol=5eps(T)
    O.set_command!(dm, command)
    O.update_surface!(dm)
    @test vec(O.surface_opd(dm)) ≈ expected * T[-0.5, 0.15] rtol=8eps(T)
    @test (@allocated O.update_surface!(dm)) == 0
end

@testset "registered empirical DM operator" begin
    exercise(Float32)
    exercise(Float64)
    support = trues(3, 3)
    centers = ones(2, 1)
    C = sparse(ones(1, 1))
    K = ones(3, 3)
    @test_throws AOS.DimensionMismatchError O.empirical_influence_basis(ones(2, 3), centers; support)
    @test_throws AOS.DimensionMismatchError O.prepare_empirical_influences(K, centers,
        sparse(ones(2, 1)); support)
    @test_throws AOS.InvalidConfiguration O.prepare_empirical_influences(K, centers, C;
        support, piston=[NaN])
    @test_throws AOS.InvalidConfiguration O.prepare_empirical_influences(K, centers,
        sparse(fill(1e70, 1, 1)); support, T=Float32)
    @test_throws AOS.InvalidConfiguration O.empirical_influence_basis(zeros(3, 3), centers; support)
end

end
