function ghost_test_field(u, λ, dx)
    meta = OpticalPlaneMetadata(PupilPlane(), u; coordinate_domain=MetricCoordinates(),
        sampling=(dx, dx), spectral=MonochromaticChannel(λ))
    return ElectricField(meta, u)
end

function ghost_allocations(owner)
    Optics.propagate_ghost_paths!(owner)
    return @allocated Optics.propagate_ghost_paths!(owner)
end

@testset "Airy transmission, path order and pruning" begin
    λ = 1e-6
    front = Optics.OpticalInterface()
    ideal = Optics.OpticalInterface(ideal=true)
    for T in (Float32, Float64), fraction in (0.0, 0.21, 0.5)
        u = ones(Complex{T}, 12, 12)
        field = ghost_test_field(u, λ, 50e-6)
        thickness = (6000 + fraction) * λ / 3
        gaps = (Optics.OpticalLayer(1.5, thickness),)
        make(; kw...) = Optics.prepare_ghost_paths(field, (front, front), gaps; kw...)
        o = make(max_bounces=20)
        image = Optics.propagate_ghost_paths!(o)
        @test length(o.plan.ledger) == 11
        @test o.plan.ledger[3].bounces == [2, 1, 2, 1]
        @test o.plan.ledger[3].passes == [5]
        @test o.plan.search.propagations == 21
        # A face cannot transmit a second time immediately after reflecting.
        # The fourth-order field includes two transmissions and four reflections.
        tol = T == Float32 ? 5e-6 : 1e-11
        @test all(x -> isapprox(x, 0.96 * 0.2^4; rtol=tol), o.envelopes[3])
        airy = 1 / (1 + 4 * 0.04 / 0.96^2 * sinpi(fraction)^2)
        @test all(x -> isapprox(x, airy; rtol=tol), image)
        @test ghost_allocations(o) == 0
        @test all(isone, u)
        pruned = make(max_bounces=4, min_power=1e-5)
        @test length(pruned.envelopes) == 2
        @test pruned.plan.search.pruned > 0
        @test length(make(min_power=1).envelopes) == 1
        direct = Optics.prepare_ghost_paths(field, (ideal, ideal), gaps)
        @test length(direct.envelopes) == 1
        @test Optics.propagate_ghost_paths!(direct) ≈ ones(12, 12) rtol=tol
        @test_throws ArgumentError make(max_visits=1)
        @test_throws ArgumentError make(max_paths=1)
        @test_throws ArgumentError make(max_bounces=3)
        @test_throws ArgumentError make(min_power=-1)
        @test_throws ArgumentError make(output_size=11)
    end
end

@testset "Two plates against independent Fourier eigenmodes" begin
    n, dx = 19, 50e-6
    modes = [(1, -3), (-4, 2), (0, 0)]
    weights = (1.0, 0.7im, -0.3)
    waves = [[cispi(2 * (a * i + b * j) / n) for i in 1:n, j in 1:n] for (a, b) in modes]
    u = sum(weights .* waves)
    gaps = (Optics.OpticalLayer(1.5, 0.002), Optics.OpticalLayer(1, 0.003),
        Optics.OpticalLayer(1.45, 0.001))
    faces = ntuple(_ -> Optics.OpticalInterface(), 4)
    # Each pair adds one round trip between its two faces. Count the
    # intermediate transmissions and reflection signs independently.
    r = [-0.2, 0.2, -0.45 / 2.45, 0.45 / 2.45]
    t = sqrt.(1 .- r.^2)
    lengths = [0.002, 0.003, 0.001]
    indices = [1.5, 1, 1.45]
    for λ in (550e-9, 1060e-9, 1550e-9)
        o = Optics.prepare_ghost_paths(ghost_test_field(u, λ, dx), faces, gaps; max_bounces=4)
        fill!(o.image, NaN)
        foreach(e -> fill!(e, NaN), o.envelopes)
        image = Optics.propagate_ghost_paths!(o)
        ledger = o.plan.ledger
        @test length(ledger) == 38
        @test issorted([p.bounces for p in ledger])
        @test allunique([p.bounces for p in ledger])
        @test o.plan.search.propagations < sum(p -> sum(p.passes), ledger)
        total = zero(u)
        for (path, envelope) in zip(ledger, o.envelopes)
            gain = prod(t)
            passes = ones(Int, 3)
            for k in 1:2:length(path.bounces)
                b, a = path.bounces[k], path.bounces[k + 1]
                @test a < b
                gain *= -r[b] * r[a] * prod(t[(a + 1):(b - 1)])^2
                passes[a:(b - 1)] .+= 2
            end
            @test path.passes == passes
            delay = sum((passes .- 1) .* lengths .* indices)
            @test path.phase_m ≈ delay
            @test path.group_m ≈ delay
            z = sum(passes .* lengths ./ indices)
            phases = [cispi(-λ * z * (a^2 + b^2) / (n * dx)^2) for (a, b) in modes]
            reference = gain * sum(weights .* waves .* phases)
            @test envelope ≈ reference rtol=2e-13
            @test path.power_bound ≈ abs2(gain)
            total .+= reference .* cispi(2 * delay / λ)
        end
        @test image ≈ abs2.(total) rtol=1e-11
        delays = reshape([p.phase_m for p in ledger], 1, :)
        cube = Optics.prepare_spectral_cube(o.envelopes, [λ], [λ], delays)
        @test Optics.synthesize_spectral_cube!(cube)[:, :, 1] ≈ image rtol=2e-13
    end
end

@testset "Live screens, complementary patterns, cement and stops" begin
    λ = 1e-6
    n = 16
    u = ones(ComplexF64, n, n)
    field = ghost_test_field(u, λ, 30e-6)
    front = Optics.OpticalInterface()
    stop = ones(n, n)
    stop[1, :] .= 0.5
    opd = zeros(n, n)
    screen = Optics.OpticalInterface(ideal=true, aperture=stop, opd_m=opd)
    plate = Optics.OpticalLayer(1.5, 0)
    o = Optics.prepare_ghost_paths(field, (front, screen, front), (plate, plate))
    @test length(o.envelopes) == 2
    @test ghost_allocations(o) == 0
    for shift in (0.0, 0.125)
        opd[2:end, :] .= λ * shift
        snapshot = copy(opd)
        u[3, 4] += 0.2im
        response = stop .* cispi.(2 .* opd ./ λ)
        Optics.propagate_ghost_paths!(o)
        @test o.envelopes[1] ≈ 0.96 .* u .* response
        @test o.envelopes[2] ≈ 0.0384 .* u .* response.^3
        @test opd == snapshot
    end

    # A reflection at a cemented interface returns via the front surface,
    # then transmits through the pattern. Fractional coverage tests both ports.
    pattern = [i < j ? 1.0 : i == j ? 0.3 : 0.0 for i in 1:n, j in 1:n]
    mask = Optics.OpticalInterface(pattern=pattern, blocked_reflection=0.7im)
    ideal = Optics.OpticalInterface(ideal=true)
    gaps = (plate, Optics.OpticalLayer(1.6, 0))
    m = Optics.prepare_ghost_paths(field, (front, mask, ideal), gaps)
    Optics.propagate_ghost_paths!(m)
    @test m.plan.ledger[2].bounces == [2, 1]
    @test m.envelopes[1] ≈ sqrt(0.96 * (1 - (0.1 / 3.1)^2)) .* u .* pattern
    reflected = (-0.1 / 3.1) .* pattern .+ 0.7im .* (1 .- pattern)
    transmitted = sqrt(1 - (0.1 / 3.1)^2) .* pattern
    @test m.envelopes[2] ≈ sqrt(0.96) * 0.2 .* u .* reflected .* transmitted
    @test m.plan.ledger[2].power_bound > maximum(abs2, m.envelopes[2])
    @test_throws DimensionMismatch Optics.prepare_ghost_paths(field, (front,), gaps)
    @test_throws ArgumentError Optics.OpticalInterface(blocked_reflection=2, pattern=pattern)
    @test_throws ArgumentError Optics.prepare_ghost_paths(field,
        (front, Optics.OpticalInterface(aperture=fill(-1, n, n))), (plate,))
end

@testset "Plate tilt, wedge, curvature and image displacement" begin
    n, dx, λ = 128, 20e-6, 1e-6
    q = ((1:n) .- (n + 1) / 2) .* dx
    α = 12λ / (n * dx)
    flat = Optics.OpticalInterface()
    tilt = Optics.OpticalInterface(tilt_rad=(α, 0))
    u = ones(ComplexF64, n, n)
    field = ghost_test_field(u, λ, dx)
    wedge = Optics.prepare_ghost_paths(field, (flat, tilt), (Optics.OpticalLayer(1.5, 0),))
    Optics.propagate_ghost_paths!(wedge)
    # Snell at small angles gives (n-1)α in air and the internal reflection
    # contributes an additional 2nα to the transverse optical momentum.
    for (k, angle) in enumerate((0.5α, 3.5α))
        e = wedge.envelopes[k]
        @test e[2:end, :] ≈ e[1:(end - 1), :] .* cispi(2 * angle * dx / λ)
    end
    lens = Optics.OpticalInterface(curvature_per_m=4)
    curved = Optics.prepare_ghost_paths(field, (lens, flat), (Optics.OpticalLayer(1.5, 0),))
    Optics.propagate_ghost_paths!(curved)
    @test curved.envelopes[1] ≈ [0.96 * cispi(-2 * (x^2 + y^2) / λ) for x in q, y in q]

    d = 0.012
    u .= [exp(-(x^2 + y^2) / (150e-6)^2) for x in q, y in q]
    parallel = Optics.prepare_ghost_paths(field, (tilt, tilt), (Optics.OpticalLayer(1.5, d),))
    Optics.propagate_ghost_paths!(parallel)
    centroid(e) = sum(abs2.(e) .* q) / sum(abs2, e)
    direct, echo = centroid.(parallel.envelopes)
    @test direct ≈ -0.5α * d / 1.5 atol=1e-12
    @test echo - direct ≈ 2α * d / 1.5 atol=1e-12
end

@testset "Detector grid phase, centering and flux" begin
    for (n, m) in ((11, 16), (12, 19))
        mode(a, b, side) = [cispi(2 * (a * (i - (side + 1) / 2) + b * (j - (side + 1) / 2)) / side)
            for i in 1:side, j in 1:side]
        samples(side) = mode(2, -3, side) + 0.7im * mode(-(n ÷ 2), 0, side)
        field = ghost_test_field(samples(n), 1e-6, 20e-6)
        o = Optics.prepare_ghost_paths(field, (Optics.OpticalInterface(),), (); output_size=m)
        @test ghost_allocations(o) == 0
        @test o.plan.output_pitch_m ≈ 20e-6 * n / m
        @test o.envelopes[1] ≈ samples(m) * (n / m) rtol=1e-13
        @test sum(o.image) ≈ sum(abs2, field.values) rtol=1e-13
    end
end

@testset "Coated dispersive plate and a live, shared OPD" begin
    λ = 788e-9
    cd = (1.03961212, 0.00600069867, 0.231792344, 0.0200179144, 1.01046945, 103.560653)
    glass = Optics.SellmeierGlass(Dict{String,Union{Int,typeof(cd)}}("formula" => 2, "CD" => cd))
    films = (Optics.OpticalLayer(1.35, 89e-9), Optics.OpticalLayer(2.18, 75e-9))
    opd = fill(λ / 13, 13, 13)
    field = ghost_test_field(ones(ComplexF64, size(opd)), λ, 50e-6)
    faces = (Optics.OpticalInterface(; films, opd_m=opd), Optics.OpticalInterface(opd_m=opd))
    o = Optics.prepare_ghost_paths(field, faces, (Optics.OpticalLayer(glass, 0.002),))
    rear = Optics.coating_coefficients(glass, 1, (), λ)
    fore = Optics.coating_coefficients(1, glass, films, λ)
    back = Optics.coating_coefficients(1, glass, films, λ; reverse=true)
    indices = Optics.material_indices(glass, λ)
    @test o.plan.ledger[2].group_m ≈ 0.004 * indices.group
    @test o.plan.ledger[2].phase_m ≈ 0.004 * indices.phase
    for cycles in (1 / 13, -1 / 7)
        fill!(opd, λ * cycles)
        metrics = Optics.ghost_path_metrics!(o)
        direct = fore.t * rear.t * cispi(4cycles)
        echo = direct * rear.r * back.r * cispi(4cycles)
        @test o.envelopes[1] ≈ fill(direct, size(opd))
        @test o.envelopes[2] ≈ fill(echo, size(opd))
        row = only(metrics.paths)
        ratio = echo / direct * cispi(2 * 0.004 * indices.phase / λ)
        @test row.group_m ≈ 0.004 * indices.group
        @test row.relative_power ≈ abs2(ratio)
        @test row.direct_interference ≈ 2 * real(ratio)
        @test row.max_direct_interference ≈ 2 * abs(ratio)
        @test metrics.fractional_change ≈ abs2(1 + ratio) - 1
    end
end

@testset "Integrated ghost power and signed interference" begin
    λ = 1e-6
    n = 1.5
    face = Optics.OpticalInterface()
    ideal = Optics.OpticalInterface(ideal=true)
    # Half a wave of excess path makes the first return destructive.
    d = λ / (4n)
    for T in (Float32, Float64)
        u = ones(Complex{T}, 9, 9)
        field = ghost_test_field(u, λ, 50e-6)
        gaps = (Optics.OpticalLayer(n, d),)
        model = Optics.prepare_ghost_paths(field, (face, face), gaps; max_bounces=4)
        fill!(model.image, NaN)
        foreach(e -> fill!(e, NaN), model.envelopes)
        report = Optics.ghost_path_metrics!(model)
        tol = T == Float32 ? 5e-6 : 1e-12
        @test report.direct_power ≈ length(u) * 0.96^2 rtol=tol
        @test length(report.paths) == 2
        a, b = report.paths
        @test (a.index, b.index) == (2, 3)
        @test a.phase_m ≈ λ / 2
        @test b.group_m ≈ λ
        @test a.relative_power ≈ 0.04^2 rtol=tol
        @test b.relative_power ≈ 0.04^4 rtol=tol
        @test a.direct_interference ≈ -0.08 rtol=tol
        @test a.max_direct_interference ≈ 0.08 rtol=tol
        @test b.direct_interference ≈ 2 * 0.04^2 rtol=tol
        # Dropping interference between the two echoes misses -2R³.
        @test report.fractional_change ≈ (1 - 0.04 + 0.04^2)^2 - 1 rtol=tol
        @test sum(model.image) ≈ (1 + report.fractional_change) * report.direct_power rtol=tol
        fill!(u, 2)
        @test Optics.ghost_path_metrics!(model).direct_power ≈ 4 * report.direct_power rtol=tol
        clear = Optics.prepare_ghost_paths(field, (ideal, ideal), gaps)
        absent = Optics.ghost_path_metrics!(clear)
        @test isempty(absent.paths)
        @test iszero(absent.fractional_change)
        fill!(u, 0)
        @test_throws ArgumentError Optics.ghost_path_metrics!(model)
    end
end
