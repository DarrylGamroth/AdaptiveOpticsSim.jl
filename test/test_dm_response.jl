module DMResponseTests

using Test, LinearAlgebra, SparseArrays
import AdaptiveOpticsSim as AOS
const O = AOS.Optics

function test_mirror(T; actuator_model=nothing)
    tel = O.Telescope(; resolution=4, diameter=1, T)
    topology = O.SampledActuatorTopology(T[-0.25 0.25; 0 0]; T)
    modes = zeros(T, 16, 2)
    modes[1, 1] = modes[2, 2] = 1
    return O.DeformableMirror(tel; topology, T, actuator_model,
        influence_model=O.MeasuredInfluenceFunctions(modes))
end

function test_drive(T)
    actuator_model = O.CompositeDMActuatorModel(O.ActuatorHealthMap(T[0.5, 1]),
        O.ClippedActuators(T(-1), T(1)))
    dm = test_mirror(T; actuator_model)
    stroke = (commands=T[-1, 0, 0.5, 1], coefficients=T[-2 -4; 0 0; 2 3; 3 7])
    taps = T[1, 2, 1]
    r = O.prepare_dm_response(dm; sample_period_s=0.01, shaping=taps, stroke)
    stroke.coefficients .= NaN
    stroke.commands .= NaN
    taps .= NaN
    O.set_command!(r, T[2, -2])
    @test all(iszero, O.surface_opd(r))
    @test O.advance_response!(r)[1:2] == T[1, -1]
    O.set_command!(r, T[0, 1])
    fill!(O.surface_opd(r), T(NaN))
    @test O.update_surface!(r) === r
    @test vec(O.surface_opd(dm)) == vcat(T[1, -1], zeros(T, 14))
    @test O.advance_response!(r)[1:2] == T[2, -1]
    @test O.advance_response!(r)[1:2] == T[1, 3]
    @test O.advance_response!(r)[1:2] == T[0, 7]
    O.reset_response!(r)
    @test all(iszero, O.surface_opd(r))
    @test O.advance_response!(r, 3)[1:2] == T[0, 7]
    @test (@allocated O.advance_response!(r)) == 0
    O.reset_response!(r; equilibrate=true)
    O.set_command!(r, T[NaN, 1])
    @test_throws AOS.InvalidConfiguration O.advance_response!(r)
    O.set_command!(r, zeros(T, 2))
    @test O.advance_response!(r)[1:2] == T[0, 5]
    shared = (commands=[-1, 1], coefficients=reshape([-2, 4], 2, 1))
    r2 = O.prepare_dm_response(test_mirror(T); sample_period_s=1, stroke=shared)
    O.set_command!(r2, T[-3, 5])
    @test O.advance_response!(r2)[1:2] == T[-2, 4]
end

function test_mechanics(T)
    f, z, dt = 820.0, 0.059, 12.5e-6
    options = (; natural_frequency_hz=f, damping_ratio=z, sample_period_s=dt,
        shaping=(1, 2, 1))
    r = O.prepare_dm_response(test_mirror(T); options...)
    O.set_command!(r, T[1, -2])
    # Independent step response of the continuous equation at hold boundaries.
    b = sqrt(1-z^2)
    step(t) = t <= 0 ? 0.0 : 1-exp(-z*t)*(cos(b*t)+z/b*sin(b*t))
    tol = T === Float32 ? 2e-5 : 5e-12
    for k in 1:150
        y = sum(w * step(2π*f*dt*(k-j)) for (j, w) in zip(0:2, (1, 2, 1))) / 4
        @test O.advance_response!(r)[1:2] ≈ y .* [1, -2] atol=tol
    end
    expected = copy(O.surface_opd(r))
    O.reset_response!(r)
    @test O.advance_response!(r, 150) == expected
    @test (@allocated O.advance_response!(r)) == 0
    O.reset_response!(r; equilibrate=true)
    @test O.surface_opd(r)[1:2] == [1, -2]
    @test O.advance_response!(r, 5)[1:2] ≈ [1, -2] atol=tol

    # The separable grid and empirical path must both use realized commands.
    tel = O.Telescope(; resolution=8, diameter=1, T)
    grid = O.DeformableMirror(tel; n_act=3, T)
    modes = O.materialize_influence_matrix(grid)
    u = T.(1:9)
    shaped = O.prepare_dm_response(grid; sample_period_s=dt, shaping=(1, 3))
    O.set_command!(shaped, u)
    @test vec(O.advance_response!(shaped)) ≈ modes * (u ./ 4) rtol=10eps(T)
    M = O.prepare_empirical_influences(ones(1, 1), [1 2; 1 1], sparse(T[1 0.5; 0 -1]);
        support=trues(8, 8), T)
    dm = O.DeformableMirror(tel; T, topology=O.SampledActuatorTopology(T[-0.25 0.25; 0 0]; T),
        influence_model=O.MeasuredInfluenceFunctions(M))
    temporal = O.prepare_dm_response(dm; sample_period_s=dt, shaping=(1, 3))
    O.set_command!(temporal, T[2, -2])
    @test O.advance_response!(temporal)[1:2] == T[0.25, 0.5]
end

@testset "Explicit DM clock and stroke" begin
    for T in (Float32, Float64)
        test_drive(T)
        test_mechanics(T)
    end
    dm = test_mirror(Float32)
    for options in ((; sample_period_s=0), (; natural_frequency_hz=1), (; damping_ratio=0.2),
            (; shaping=(1, -1)), (; shaping=()), (; shaping=(Inf,)),
            (; stroke=(commands=[1, 1 + eps()], coefficients=ones(2, 1))))
        @test_throws AOS.InvalidConfiguration O.prepare_dm_response(dm;
            merge((; sample_period_s=0.01), options)...)
    end
    @test_throws AOS.DimensionMismatchError O.prepare_dm_response(dm; sample_period_s=1,
        stroke=(commands=[0, 1], coefficients=ones(2, 3)))
    r = O.prepare_dm_response(dm; sample_period_s=1)
    @test_throws AOS.InvalidConfiguration O.advance_response!(r, 0)
end

end
