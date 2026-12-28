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

function test_memory(T)
    dt = 0.25
    fractions = [0.3, 0.1]
    pattern = reshape(Float64.(1:16), 4, 4)
    weights = [0.5, 1.5]
    creep = ((time_constant_s=4, fraction=fractions), (time_constant_s=12, fraction=0.05))
    thermal = (time_constant_s=8, power_weights=weights, opd_per_power=pattern)
    dm = test_mirror(T)
    r = O.prepare_dm_response(dm; sample_period_s=dt, creep, thermal)
    fill!(fractions, NaN)
    fill!(weights, NaN)
    fill!(pattern, NaN)
    u = T[0.5, -0.25]
    O.set_command!(r, u)
    tol = T === Float32 ? 4eps(T) : 1e-13
    heat = (0.5 * 0.5^2 + 1.5 * 0.25^2) .* collect(1:16)
    memory(t) = u .* ([0.3, 0.1] .* (1-exp(-t/4)) .+ 0.05 * (1-exp(-t/12)))
    expected = heat .* (1-exp(-3/8))
    expected[1:2] .+= u + memory(3)
    @test vec(O.advance_response!(r, 12)) ≈ expected rtol=tol
    fill!(O.surface_opd(r), T(NaN))
    O.update_surface!(r)
    @test vec(O.surface_opd(r)) ≈ expected rtol=tol
    O.set_command!(r, -u)
    expected = heat .* (1-exp(-7/8))
    expected[1:2] .+= -u + memory(7) - 2memory(4)
    @test vec(O.advance_response!(r, 16)) ≈ expected rtol=tol
    O.set_command!(r, zeros(T, 2))
    expected = heat .* ((1-exp(-7/8)) * exp(-2/8))
    expected[1:2] .+= memory(9) - 2memory(6) + memory(2)
    @test vec(O.advance_response!(r, 8)) ≈ expected rtol=tol
    @test (@allocated O.advance_response!(r)) == 0
    O.reset_response!(r)
    @test all(iszero, O.advance_response!(r))
    O.set_command!(r, u)
    O.reset_response!(r; equilibrate=true)
    expected = copy(heat)
    expected[1:2] .+= u .* [1.35, 1.15]
    @test vec(O.surface_opd(r)) ≈ expected rtol=tol
    @test vec(O.advance_response!(r, 30)) ≈ expected rtol=tol

    # Heating uses the shaped drive before stroke conversion. Creep uses
    # the signed static target, independent of the oscillator's transient.
    stroke = (commands=[-1, 0, 1], coefficients=[-2.0; 0; 3;;])
    thermal = ((time_constant_s=8, power_weights=[1, 0], opd_per_power=ones(4, 4)),
        (time_constant_s=1, power_weights=[0, 2], opd_per_power=fill(-1, 4, 4)))
    combined = O.prepare_dm_response(test_mirror(T); sample_period_s=dt, stroke,
        shaping=(1, 1), natural_frequency_hz=1, damping_ratio=1,
        creep=(time_constant_s=3, fraction=0.2), thermal)
    O.set_command!(combined, u)
    transient = 1 - (1 + 2π*dt) * exp(-2π*dt)
    expected = fill(0.25^2*(1-exp(-dt/8)) - 2*0.125^2*(1-exp(-dt)), 16)
    expected[1:2] .+= [0.75, -0.25] .* (transient + 0.2*(1-exp(-dt/3)))
    @test vec(O.advance_response!(combined)) ≈ expected rtol=tol
    @test (@allocated O.advance_response!(combined)) == 0
end

@testset "Signed creep and drive power" begin
    for T in (Float32, Float64)
        test_memory(T)
    end
    # A Float32 per-tick decay factor would round to one.
    dm = test_mirror(Float32)
    r = O.prepare_dm_response(dm; sample_period_s=1e-4,
        creep=(time_constant_s=7200, fraction=0.2))
    O.set_command!(r, [1, -1])
    O.advance_response!(r, 100_000)
    O.set_command!(r, zeros(2))
    @test O.advance_response!(r)[1] ≈ 0.2 * (1-exp(-10/7200)) * exp(-1e-4/7200) rtol=1e-6

    heat = (time_constant_s=1.0, power_weights=[1.0, 1.0], opd_per_power=ones(4, 4))
    for options in ((; creep=(time_constant_s=0, fraction=0.2)),
            (; creep=(time_constant_s=10, fraction=Inf)),
            (; thermal=merge(heat, (; power_weights=[-1, 1]))),
            (; thermal=merge(heat, (; time_constant_s=NaN))),
            (; thermal=merge(heat, (; opd_per_power=fill(Inf, 4, 4)))))
        @test_throws AOS.InvalidConfiguration O.prepare_dm_response(dm;
            sample_period_s=1.0, options...)
    end
    @test_throws AOS.DimensionMismatchError O.prepare_dm_response(dm; sample_period_s=1.0,
        thermal=merge(heat, (; opd_per_power=ones(1, 16))))
    @test_throws AOS.DimensionMismatchError O.prepare_dm_response(dm; sample_period_s=1.0,
        creep=(time_constant_s=1, fraction=[0.2]))
end

function test_spatial_settling(T)
    # Independent symmetric and antisymmetric coordinates. The second mode
    # rings for many periods. Its shape sign and norm are arbitrary.
    a = (shape=T[2, 2], natural_frequency_hz=400, damping_ratio=1)
    b = (shape=T[-3, 3], natural_frequency_hz=3200, damping_ratio=0.01)
    dt = 10e-6
    r = O.prepare_dm_response(test_mirror(T); sample_period_s=dt, settling_modes=(a, b))
    fill!(a.shape, NaN)
    O.set_command!(r, T[3, 1])
    fast(t) = begin
        x = 2π*3200*t
        d = sqrt(1-0.01^2)
        1 - exp(-0.01*x)*(cos(d*x) + 0.01/d*sin(d*x))
    end
    slow(t) = 1 - (1 + 2π*400*t) * exp(-2π*400*t)
    y(t) = [2slow(t) + fast(t), 2slow(t) - fast(t)]
    tol = T === Float32 ? 1e-6 : 1e-11
    for i in 1:200
        @test O.advance_response!(r)[1:2] ≈ y(i*dt) atol=tol
    end
    O.set_command!(r, T[-3, -1])
    @test O.advance_response!(r, 23)[1:2] ≈ y(223dt) - 2y(23dt) atol=tol
    @test (@allocated O.advance_response!(r)) == 0
    O.reset_response!(r)
    @test iszero(O.surface_opd(r))
    @test O.advance_response!(r)[1:2] ≈ -y(dt) atol=tol
    O.reset_response!(r; equilibrate=true)
    @test O.advance_response!(r, 20)[1:2] ≈ [-3, -1] atol=tol

    # One calibrated component replaces the common response. The rest
    # follows the original dynamics or passes through immediately.
    for common in ((;), (; natural_frequency_hz=400, damping_ratio=1))
        partial = O.prepare_dm_response(test_mirror(T); sample_period_s=dt,
            settling_modes=b, common...)
        O.set_command!(partial, T[3, 1])
        base = isempty(common) ? 2 : 2slow(20dt)
        expected = [base + fast(20dt), base - fast(20dt)]
        @test O.advance_response!(partial, 20)[1:2] ≈ expected atol=tol
        O.reset_response!(partial; equilibrate=true)
        @test O.advance_response!(partial, 20)[1:2] ≈ [3, 1] atol=tol
    end
end

@testset "Spatially dependent mirror settling" begin
    test_spatial_settling(Float32)
    test_spatial_settling(Float64)
    spec = (shape=[1, 1], natural_frequency_hz=10, damping_ratio=1)
    prepare(modes) = O.prepare_dm_response(test_mirror(Float64);
        sample_period_s=1e-4, settling_modes=modes)
    for modes in ((spec, spec), (spec, merge(spec, (; shape=[1, 0]))),
            merge(spec, (; shape=zeros(2))), merge(spec, (; shape=[1, Inf])),
            merge(spec, (; damping_ratio=0)), merge(spec, (; natural_frequency_hz=NaN)),
            (; shape=ones(2)))
        @test_throws AOS.InvalidConfiguration prepare(modes)
    end
    @test_throws AOS.DimensionMismatchError prepare(merge(spec, (; shape=[1])))
end

include("test_gas_damping.jl")
include("test_reynolds_film.jl")

end
