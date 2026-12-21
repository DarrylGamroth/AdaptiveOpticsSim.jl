include("qualification.jl")

function spatial(T, width)
    dm = mirror(T, 8, 24)
    s = dm.state
    coords = copy(Optics.actuator_coordinates(dm)')
    frequencies = T[0.5 0; 0 0.75; 1 0.5; 0.5 0]
    spec = PB.SpatialSinusoidalSpecification(coords, frequencies)
    probe = PB.SpatialSinusoidalPushPull(fill(T(20e-9), 8);
        normalization=:peak, minimum_sampled_peak=1e-6)
    blocks = C.prepare(PB.ProbeBlocks(probe), spec)
    X = copy(C.prepare(probe, spec).modal_plan.positive_commands')
    method = R.StreamedCorrection(; rtol=T(1e-4), max_rank=8)
    plan = C.prepare(method, (s.modes, nothing, blocks); block_rows=width)
    @test plan.commands === blocks
    @test size(plan.directions, 2) == 6

    M = columns(dm)
    gain = T[1 + 0.1cos(i/20) for i in axes(M, 1)]
    measured = gain .* M
    # Independent batch solution including a duplicate frequency.
    reference = M + ((measured - M) * X) * pinv(X; rtol=T(1e-4))
    fill!(s.coefs, T(1e-9))
    update_surface!(dm)
    buffers = (s.coefs, s.actuator_coefs, s.opd)
    before = map(copy, buffers)
    visits = Ref(0)
    function measure!(out, optic)
        i = visits[] += 1
        expected = isodd(i) ? X[:,cld(i,2)] : -X[:,cld(i,2)]
        @test optic === dm
        @test s.coefs ≈ expected rtol=10eps(T)
        @test s.actuator_coefs == s.coefs
        out .= gain .* vec(s.opd)
    end
    function fail!(out, optic)
        measure!(out, optic)
        visits[] == 4 && throw(InterruptException())
    end
    @test_throws InterruptException Cal._acquire_influence_correction!(fail!, dm, plan)
    @test visits[] == 4 && buffers == before
    held = T.(randn(Xoshiro(35), 64)) .* T(5e-9)
    for x in (held, -held)
        visits[] = 0
        action = Cal._acquire_influence_correction!(measure!, dm, plan)
        @test visits[] == 16 && buffers == before
        pred = C.process(action, x)
        ref = reference * x
        err = norm(pred - ref) / norm(ref)
        @test err < 100eps(T)
        println((; T, width, exposures=visits[], rank=size(plan.directions,2), err))
    end

    clipped = mirror(T, 8, 24; actuator_model=Optics.ClippedActuators(-2e-9, 2e-9))
    c = clipped.state
    fill!(c.coefs, T(1e-9))
    update_surface!(clipped)
    state = (c.coefs, c.actuator_coefs, c.opd)
    snapshot = map(copy, state)
    rejected = C.prepare(method, (c.modes, nothing, blocks); block_rows=width)
    unexpected! = (out, optic) -> error("clipped command reached measurement")
    @test_throws InvalidConfiguration Cal._acquire_influence_correction!(
        unexpected!, clipped, rejected)
    @test state == snapshot
end

@testset "Signed panel acquisition" begin
    for T in (Float32, Float64), width in (1, 13)
        spatial(T, width)
    end
end
