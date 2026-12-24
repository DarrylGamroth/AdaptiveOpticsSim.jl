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

@testset "Unit transmission preserves the phase in the adjoint" begin
    # An odd pixel count exercises the tail of the vectorized projection.
    n, λ = 17, 1.3e-6
    for T in (Float32, Float64)
        u = Complex{T}[(1 + 0.3im) * cispi(2i / n) for i in 1:n, j in 1:n]
        shape = T[80e-9 * cospi(2j / n) for i in 1:n, j in 1:n]
        opd = T[λ * sinpi(2 * (i + j) / n) / 4 for i in 1:n, j in 1:n]
        faces = (Optics.OpticalInterface(ideal=true),
            Optics.OpticalInterface(ideal=true, opd_m=opd))
        gaps = (Optics.OpticalLayer(1, 0),)
        modes = (Optics.GhostPerturbation(face=1, opd_m=shape),)
        field = ghost_test_field(u, λ, 25e-6)
        # At zero separation the two phases add pointwise. Differentiate
        # u * exp(2πim * (opd + x * shape) / λ) at x = 0 in Float64.
        d = (2π * im / λ) .* shape .* u .* cispi.(2 .* opd ./ λ)
        column = vcat(vec(real.(d)), vec(imag.(d)))
        seed = T.(column .+ 0.2 .* sin.(eachindex(column)))
        expected = dot(column, Float64.(seed))
        for limit in (0, 1 << 20)
            J = Optics.prepare_ghost_response(field, faces, gaps, modes;
                intensity=false, max_checkpoint_bytes=limit)
            @test J * T[1] ≈ column rtol=50eps(T)
            @test only(J' * seed) ≈ expected rtol=50eps(T)
        end
    end
end

@testset "Surface directions across repeated transmissions" begin
    # With zero spacing and n = 1.5 the direct and round-trip amplitudes
    # are 0.96 and 0.96 * 0.04. The screen acts once and three times.
    n, λ = 13, 1.55e-6
    for T in (Float32, Float64)
        u = Complex{T}[cispi((i + j) / n) for i in 1:n, j in 1:n]
        field = ghost_test_field(u, λ, 25e-6)
        shapes = ntuple(5) do k
            T[6e-8 * cospi(2 * (i + k * j) / n) for i in 1:n, j in 1:n]
        end
        opd = T.(0.4 .* shapes[1] .+ λ / 9)
        face = Optics.OpticalInterface()
        faces = (face, Optics.OpticalInterface(ideal=true, opd_m=opd), face)
        gap = Optics.OpticalLayer(1.5, 0)
        modes = map(a -> Optics.GhostPerturbation(face=2, opd_m=a), shapes)
        p = cispi.(2 .* opd ./ λ)
        e = 0.96 .* u .* (p .+ 0.04 .* p .^ 3)
        slope = (0.96 * 2π * im / λ) .* u .* (p .+ 0.12 .* p .^ 3)
        tol = T === Float32 ? 4e-5 : 1e-12
        for intensity in (false, true)
            J = Optics.prepare_ghost_response(field, faces, (gap, gap), modes; intensity)
            @test J.plan.reference ≈ e rtol=tol
            column(a) = intensity ? vec(2 .* real.(conj.(e) .* a)) :
                vcat(vec(real.(a)), vec(imag.(a)))
            reference = hcat(map(s -> column(slope .* s), shapes)...)
            w = T.(sin.(0.31 .* axes(reference, 1)))
            @test J' * w ≈ reference' * w rtol=tol
            y = similar(w)
            # Check even and odd active counts, including nonadjacent pairs.
            for x in (T[1, -0.4, 0.7, 0.2, 0.3], T[0, 0.1, 0, 0, 0], zeros(T, 5),
                    T[0, 0.2, 0, 0, -0.6], T[1, -0.4, 0, 0.2, 0.3])
                fill!(y, NaN)
                fill!(first(J.workspace.fields), NaN)
                @test mul!(y, J, x) ≈ reference * x rtol=tol
            end
            @test ghost_response_heap(J, ones(T, 5), y, zeros(T, 5)) == 0
        end
    end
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

@testset "Fixed entrance propagation and active zero-length gap" begin
    n, dx, λ = 16, 25e-6, 1.2e-6
    z, dz = 0.003, 0.001
    ideal = Optics.OpticalInterface(ideal=true)
    faces = (ideal, ideal, ideal)
    gaps = (Optics.OpticalLayer(1, z), Optics.OpticalLayer(1, 0))
    # Propagate one Fourier mode analytically. A fixed gap changes the
    # operating field even when it contributes no derivative of its own.
    rate = -π * λ * 5 / (n * dx)^2
    for T in (Float32, Float64)
        u = Complex{T}[cispi(2 * (i - 2j) / n) for i in 1:n, j in 1:n]
        field = ghost_test_field(u, λ, dx)
        modes = (Optics.GhostPerturbation(gap=2, thickness_m=dz),)
        J = Optics.prepare_ghost_response(field, faces, gaps, modes; intensity=false)
        @test J.plan.first_step == 2
        expected = cis(z * rate) .* u
        @test J.plan.reference ≈ expected rtol=50eps(T)
        d = vec((im * rate * dz) .* expected)
        column = vcat(real.(d), imag.(d))
        seed = T.(column)
        @test J * T[1] ≈ column rtol=50eps(T)
        @test only(J' * seed) ≈ dot(column, Float64.(seed)) rtol=50eps(T)

        # An upstream piston makes the incoming tangent nonzero. Apply
        # the nominal transfer once even with zero or two thickness terms.
        mixed = (Optics.GhostPerturbation(face=1, opd_m=λ / 8),
            Optics.GhostPerturbation(gap=1, thickness_m=dz),
            Optics.GhostPerturbation(gap=1, thickness_m=-dz / 4))
        M = Optics.prepare_ghost_response(field, faces, gaps, mixed; intensity=false)
        phase = vec(im .* expected)
        wave = vcat(real.(phase), imag.(phase))
        rates = [π / 4, rate * dz, -rate * dz / 4]
        y = similar(seed)
        for x in (T[1, 0, 0], T[1, 0, 1], T[1, -1, 0.5])
            fill!(M.workspace.output, NaN)
            fill!(M.workspace.sum, NaN)
            fill!(y, NaN)
            @test mul!(y, M, x) ≈ dot(rates, x) .* wave rtol=50eps(T)
        end
        @test M' * seed ≈ dot(wave, seed) .* rates rtol=50eps(T)
        @test ghost_response_heap(M, ones(T, 3), y, zeros(T, 3)) == 0

        # Detector gain alone has an empty optical traversal.
        gain = (Optics.GhostPerturbation(detector_gain=0.5),)
        G = Optics.prepare_ghost_response(field, faces, gaps, gain)
        @test G.plan.first_step == length(G.plan.paths.steps) + 1
        @test G * T[1] ≈ fill(0.5, n^2) rtol=50eps(T)
        @test only(G' * ones(T, n^2)) ≈ n^2 / 2 rtol=50eps(T)
    end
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
        @test J.plan.first_step == 1  # The first direction shifts the entrance.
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

        # A later direction still needs the first reflection to initialize
        # its branch. Compare with the unpruned single-column replay.
        late = Optics.prepare_ghost_response(field, faces, gaps, (last(modes),);
            intensity, output_size=13, max_bounces=4)
        fork = late.plan.paths.steps[late.plan.first_step]
        @test fork.source != fork.target
        for slot in late.workspace.tangents
            fill!(slot, NaN)
        end
        @test late * T[1] ≈ columns * T[0, 0, 0, 1] rtol=tol
        @test only(late' * w) ≈ last(expected) rtol=tol

        # Drop the reflection-gain and tilt mode. All surface directions are
        # now OPD, even with the entrance, gap and readout terms still active.
        phase_modes = (modes[1], modes[3], modes[4])
        phase = Optics.prepare_ghost_response(field, faces, gaps, phase_modes;
            intensity, output_size=13, max_bounces=4)
        @test eltype(first(phase.workspace.fields)) == T
        @test eltype(first(J.workspace.fields)) == Complex{T}
        @test eltype(first(columns.workspace.fields)) == Complex{T}
        @test phase.plan.reference == columns.plan.reference
        active = [1, 3, 4]
        x[2] = 0
        target = columns * x
        # Frozen phases and per-visit fields must survive later changes.
        fill!(screen, NaN)
        fill!(u, NaN)
        fill!(first(phase.workspace.fields), NaN)
        @test phase * x[active] ≈ target rtol=tol
        fill!(first(phase.workspace.fields), NaN)
        @test phase' * w ≈ expected[active] rtol=tol
        @test phase * x[active] ≈ target rtol=tol
        @test ghost_response_heap(phase, x[active], similar(w), zeros(T, 3)) == 0
    end
end
