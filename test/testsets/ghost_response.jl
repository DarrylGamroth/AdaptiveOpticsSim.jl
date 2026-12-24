function perturbed_plate(x, T=Float64)
    n, dx, λ = 15, 32e-6, 1.12e-6
    q = (0:(n - 1)) ./ n
    u = Complex{T}[(1 + 0.2cospi(4 * (a - x[6] / n))) * (1 + 0.3im * sinpi(2b))
        for a in q, b in q]
    field = ghost_test_field(u, λ, dx)
    shape = T[60e-9 * sinpi(2 * (a + 2b)) for a in q, b in q]
    screen = T.((0.4 + x[1]) .* shape)
    mask = [0.55 + 0.2cospi(2 * (2a + b - x[5] / n)) for a in q, b in q]
    faces = (Optics.OpticalInterface(), Optics.OpticalInterface(ideal=true, opd_m=screen),
        Optics.OpticalInterface(ideal=true, pattern=mask,
            blocked_reflection=(0.22 - 0.08im) * (1 + (1 + 0.5im) * x[4]),
            tilt_rad=(1e-4 * (0.4 + x[3]), 0)), Optics.OpticalInterface(ideal=true))
    gaps = (Optics.OpticalLayer(1.5, 0.001), Optics.OpticalLayer(1.5, 0.001 + 1e-7 * x[2]),
        Optics.OpticalLayer(1, 0.001))
    readout = [0.3cospi((i - j) / 18) for i in 1:18, j in 1:18]
    modes = (Optics.GhostPerturbation(face=2, opd_m=shape),
        Optics.GhostPerturbation(gap=2, thickness_m=1e-7),
        Optics.GhostPerturbation(face=3, tilt_rad=(1e-4, 0)),
        Optics.GhostPerturbation(face=3, reflection_gain=1 + 0.5im),
        Optics.GhostPerturbation(face=3, mask_shift_m=(0, dx)),
        Optics.GhostPerturbation(input_shift_m=(dx, 0)),
        Optics.GhostPerturbation(detector_gain=readout))
    return field, faces, gaps, modes, readout
end

function plate_measurement(x, intensity)
    field, faces, gaps, _, readout = perturbed_plate(x)
    m = Optics.prepare_ghost_paths(field, faces, gaps; output_size=18, max_bounces=4)
    image = Optics.propagate_ghost_paths!(m)
    intensity && return vec(image .* (1 .+ x[7] .* readout))
    total = vec(m.workspace.total)
    return vcat(real.(total), imag.(total))
end

function ghost_response_heap(J, x, y, g)
    mul!(y, J, x)
    mul!(g, J', y)
    return @allocated begin
        mul!(y, J, x)
        mul!(g, J', y)
    end
end

@testset "Fixed-topology multipath sensitivities" begin
    for T in (Float32, Float64), intensity in (false, true)
        field, faces, gaps, modes, readout = perturbed_plate(zeros(7), T)
        count = intensity ? 7 : 6
        J = Optics.prepare_ghost_response(field, faces, gaps, modes[1:count];
            intensity, max_bounces=4, output_size=18)
        @test size(J) == (intensity ? 324 : 648, count)
        @test length(J.plan.paths.ledger) == 3
        # A changed input must not move the point of linearization.
        fill!(field.values, NaN)
        fill!(faces[2].opd_m, NaN)
        fill!(modes[1].opd_m, NaN)
        fill!(readout, NaN)
        tol = T == Float32 ? 3e-5 : 1e-6
        for j in 1:count
            v = zeros(7)
            v[j] = 1
            h = 1e-4
            diff = (plate_measurement(h * v, intensity) - plate_measurement(-h * v, intensity)) / (2h)
            @test norm(diff) > 1e-4
            @test J * T.(v[1:count]) ≈ diff rtol=tol
        end
        x = T.(cos.(1:count))
        y = T.(sin.((1:size(J, 1)) .* 0.13))
        @test dot(J * x, y) ≈ dot(x, J' * y) atol=200eps(T)
        @test ghost_response_heap(J, x, y, similar(x)) == 0
        @test_throws DimensionMismatch mul!(y, J, x[2:end])
        @test_throws ArgumentError mul!(y, J, view(y, 1:count))
    end
    field, faces, gaps, modes, _ = perturbed_plate(zeros(7))
    for invalid in (Optics.GhostPerturbation(gap=4), Optics.GhostPerturbation(thickness_m=1),
            Optics.GhostPerturbation(face=1, mask_shift_m=(1, 0)), Optics.GhostPerturbation(tilt_rad=(0, 1)))
        @test_throws ArgumentError Optics.prepare_ghost_response(field, faces, gaps, (invalid,))
    end
    @test_throws ArgumentError Optics.prepare_ghost_response(field, faces, gaps, modes; intensity=false, output_size=18)
end

# An independent Fourier-series oracle. The on-axis mode and two slanted
# waves propagate by their analytic eigenvalues through up to two round trips.
function plate_series(λ, state, illumination)
    n, dx = 12, 40e-6
    d = 0.002 + state[1] * 1e-7
    incident, transmitted = zeros(ComplexF64, n, n), zeros(ComplexF64, n, n)
    for (kx, ky, gain) in ((0, 0, 1.0), (1, -2, illumination), (-3, 1, 0.15im))
        wave = [gain * cispi(2 * (kx * (i - state[2]) + ky * j) / n)
            for i in 1:n, j in 1:n]
        incident .+= wave
        for order in 0:2
            z = (2order + 1) * d / 1.5
            reduced = cispi(-λ * z * (kx^2 + ky^2) / (n * dx)^2)
            phase = cispi(2 * (3order * d) / λ)
            transmitted .+= (0.96 * 0.04^order * reduced * phase) .* wave
        end
    end
    return ghost_test_field(incident, λ, dx), transmitted
end

@testset "Projected fit and held-out optical predictions" begin
    λ = 1.55e-6
    truth = [0.00012, -0.00018]
    faces = (Optics.OpticalInterface(), Optics.OpticalInterface())
    plate = (Optics.OpticalLayer(1.5, 0.002),)
    modes = (Optics.GhostPerturbation(gap=1, thickness_m=1e-7),
        Optics.GhostPerturbation(input_shift_m=(40e-6, 0)), Optics.GhostPerturbation(detector_gain=1))
    _, target = plate_series(λ, truth, 0.55im)
    estimate = zeros(3)
    for iteration in 1:3
        # Recompute the linearization after the step. A multiplicative
        # source flux is exactly degenerate with detector gain.
        field, base = plate_series(λ, estimate, 0.55im)
        current = (Optics.OpticalLayer(1.5, 0.002 + estimate[1] * 1e-7),)
        J = Optics.prepare_ghost_response(field, faces, current, modes; max_bounces=4)
        @test J.plan.reference ≈ base rtol=1e-11
        nuisance = reshape(abs2.(base), :, 1)
        fit = AdaptiveOpticsSim.Calibration.prepare_projected_reconstruction(
            J, ones(144), nuisance, Matrix{Float64}(I, 3, 3); valid=trues(144), rtol=1e-8)
        @test fit.diagnostics.rank == 2
        signal = vec(1.002 .* abs2.(target) .- abs2.(J.plan.reference))
        estimate .+= AdaptiveOpticsCalibration.process(fit, signal)
        @test norm(AdaptiveOpticsCalibration.process(fit, vec(nuisance))) < 1e-10
    end
    @test estimate[1:2] ≈ truth rtol=1e-6
    @test abs(estimate[3]) < 1e-9

    σ = 644010 .+ 24 .* (0:16)
    held = zeros(12, 12, length(σ))
    predicted = similar(held)
    initial = similar(held)
    for (c, s) in enumerate(σ)
        beam, nominal = plate_series(1 / s, zeros(2), -0.8)
        _, actual = plate_series(1 / s, truth, -0.8)
        B = Optics.prepare_ghost_response(beam, faces, plate, modes[1:2];
            intensity=false, max_bounces=4)
        correction = B * estimate[1:2]
        estimate_field = nominal .+ reshape(complex.(correction[1:144], correction[145:end]), 12, 12)
        @test norm(estimate_field - actual) < 0.002 * norm(actual - nominal)
        held[:, :, c] = abs2.(actual)
        predicted[:, :, c] = abs2.(estimate_field)
        initial[:, :, c] = abs2.(nominal)
        # Fixed low-intensity region around the destructive fringe, normalized
        # by incident peak. Throughput uses all cells and total incident power.
        contrast(e) = sum(abs2, view(e, 1:2, 1:1)) / (2 * maximum(abs2, beam.values))
        throughput(e) = sum(abs2, e) / sum(abs2, beam.values)
        @test abs(contrast(estimate_field) - contrast(actual)) < 1e-6
        @test abs(throughput(estimate_field) - throughput(actual)) < 1e-6
    end
    @test norm(predicted - held) < 0.002 * norm(initial - held)
    f = Optics.prepare_opd_transform(σ; bins=[0, 1, 3, 7])
    out = Optics.transform_opd!(zeros(ComplexF64, 12, 12, 4), f, predicted)
    oracle = cat([sum(held[:, :, c] .* cispi(-2 * s * d) for (c, s) in enumerate(σ)) ./ length(σ)
        for d in f.plan.opd_m]...; dims=3)
    previous = Optics.transform_opd!(similar(out), f, initial)
    @test norm(out - oracle) < 0.002 * norm(previous - oracle)
end

@testset "Zero separation, uniform piston and field null" begin
    n, dx, λ = 12, 25e-6, 1.0e-6
    wave = [cispi(2 * (i - 2j) / n) for i in 1:n, j in 1:n]
    field = ghost_test_field(wave, λ, dx)
    ideal = Optics.OpticalInterface(ideal=true)
    modes = (Optics.GhostPerturbation(gap=1, thickness_m=0.001),
        Optics.GhostPerturbation(face=1, opd_m=λ / 8))
    B = Optics.prepare_ghost_response(field, (ideal, ideal), (Optics.OpticalLayer(1, 0),),
        modes; intensity=false)
    v = vec(wave .* (im * π * (1 / 4 - λ * 0.001 * 5 / (n * dx)^2)))
    @test B * ones(2) ≈ vcat(real.(v), imag.(v))
    stop = Optics.OpticalInterface(aperture=zeros(n, n))
    dark = Optics.prepare_ghost_response(field, (ideal, stop),
        (Optics.OpticalLayer(1, 0.001),), modes)
    @test iszero(dark * ones(2))
    @test iszero(dark' * ones(n^2))
end

@testset "Reverse traversal of multiple branching surfaces" begin
    # Lossy surfaces and a zero gap rule out reconstructing primal fields
    # by dividing by a mask. Even-grid interpolation has a complex kernel.
    n = 10
    for T in (Float32, Float64), intensity in (true, false)
        u = Complex{T}[cispi(0.04i * j) for i in 1:n, j in 1:n]
        field = ghost_test_field(u, 1.13e-6, 42e-6)
        screen = T[7e-8cospi(0.4i - 0.2j) for i in 1:n, j in 1:n]
        mask = T[i > 2 && j > 1 ? 0.8 : 0 for i in 1:n, j in 1:n]
        face = Optics.OpticalInterface()
        faces = (face, Optics.OpticalInterface(opd_m=screen, aperture=mask), face, face)
        gaps = (Optics.OpticalLayer(1.5, 0.001), Optics.OpticalLayer(1, 0),
            Optics.OpticalLayer(1.45, 0.002))
        modes = (Optics.GhostPerturbation(face=2, opd_m=screen, gap=3, thickness_m=4e-8,
                input_shift_m=(5e-6, -2e-6), detector_gain=intensity ? 0.2 : 0),
            Optics.GhostPerturbation(face=2, reflection_gain=0.3im, tilt_rad=(0, 2e-5)),
            Optics.GhostPerturbation(gap=2, thickness_m=2e-7),
            Optics.GhostPerturbation(face=4, opd_m=3e-8, gap=3, thickness_m=-1e-7))
        build(limit) = Optics.prepare_ghost_response(field, faces, gaps, modes;
            intensity, output_size=13, max_bounces=4, max_checkpoint_bytes=limit)
        J = build(64 * 1024^2)
        @test length(J.plan.paths.ledger) == 38
        @test !isnothing(J.plan.checkpoints)
        bytes = sum(c -> count(!isnothing, (c.source, c.spectrum, c.exit)),
            J.plan.checkpoints) * sizeof(u)
        @test !isnothing(build(bytes).plan.checkpoints)
        @test isnothing(build(bytes - 1).plan.checkpoints)
        @test_throws ArgumentError build(-1)
        columns = build(0)
        @test isnothing(columns.plan.checkpoints)
        @test columns.plan.reference == J.plan.reference
        x = T[0.5, 0.1, -0.3, 0.7]
        w = T.(sin.((1:size(J, 1)) .* 0.37))
        tol = T === Float32 ? 8e-5 : 2e-12
        expected = columns' * w
        gradient = fill(T(NaN), length(x))
        for slot in J.workspace.tangents
            fill!(slot, NaN)
        end
        @test mul!(gradient, J', w) ≈ expected rtol=tol
        @test J * x ≈ columns * x rtol=tol
        @test iszero(mul!(gradient, J', zero(w)))
        @test mul!(gradient, J', w) ≈ expected rtol=tol
        @test ghost_response_heap(J, x, similar(w), gradient) == 0
    end
end
