import ChainRulesCore as CRC

# Independent dense Fourier propagation, explicitly enumerating the direct
# and once-reflected round trip. The middle OPD is encountered three times.
function plate_dft(n, m, λ, dx)
    frequencies = -fld(n, 2):(cld(n, 2) - 1)
    basis(side) = [cispi(2 * (i - (side + 1) / 2) * k / side) / sqrt(side)
        for i in 1:side, k in frequencies]
    native, fine = basis(n), basis(m)
    interpolate = fine * native'
    z = 0.001
    phase = [cispi(-λ * z * (i^2 + j^2) / (1.5 * (n * dx)^2))
        for i in frequencies, j in frequencies]
    function drift(field)
        spectrum = native' * field * conj(native)
        return native * (phase .* spectrum) * transpose(native)
    end
    function evaluate(u, opd)
        screen = cispi.(2 .* opd ./ λ)
        pass(field) = drift(screen .* drift(field))
        direct = pass(u)
        echo = pass(pass(direct))
        # Intensity reflectance 0.04 at each glass-to-air interface.
        total = 0.96 .* (direct .+ (0.04 * cispi(12z / λ)) .* echo)
        return interpolate * total * transpose(interpolate)
    end
    return evaluate
end

function pixel_derivative(loss, values, step)
    out = similar(real.(values))
    for i in eachindex(values)
        moved = copy(values)
        moved[i] += step
        plus = loss(moved)
        moved[i] = values[i] - step
        out[i] = (plus - loss(moved)) / (2 * abs(step))
    end
    return out
end

@testset "Nonlinear optical pullback against dense Fourier sums" begin
    λ, dx, n = 1.55e-6, 25e-6, 6
    for T in (Float32, Float64), m in (n, 9)
        u = Complex{T}[(0.9 + 0.07i) * cispi(0.13i - 0.2j) for i in 1:n, j in 1:n]
        opd = T[7e-8cospi(0.7i + 0.3j) for i in 1:n, j in 1:n]
        screens = (nothing, opd, nothing)
        face = Optics.OpticalInterface()
        faces = (face, Optics.OpticalInterface(ideal=true, opd_m=copy(opd)), face)
        gaps = ntuple(_ -> Optics.OpticalLayer(1.5, 0.001), 2)
        model = Optics.prepare_ghost_paths(ghost_test_field(copy(u), λ, dx), faces, gaps;
            output_size=m)
        fill!(model.image, NaN)
        fill!(model.workspace.total, NaN)
        fill!(model.input, NaN)
        fill!(faces[2].opd_m, NaN)
        y, back = CRC.rrule(Optics.ghost_field, model, u, screens)
        @test y == Optics.ghost_field(model, u, screens)
        @test all(isnan, model.image) && all(isnan, model.workspace.total)
        oracle = plate_dft(n, m, λ, dx)
        input, screen = ComplexF64.(u), Float64.(opd)
        tol = T === Float32 ? 1e-5 : 1e-8
        @test y ≈ oracle(input, screen) rtol=tol
        seed = Complex{T}[cispi(0.07i * j) for i in 1:m, j in 1:m]
        loss(v, s) = real(dot(seed, oracle(v, s)))
        re = pixel_derivative(v -> loss(v, screen), input, 1e-5)
        im_part = pixel_derivative(v -> loss(v, screen), input, 1e-5im)
        ds = pixel_derivative(s -> loss(input, s), screen, 1e-11)
        # An AD engine may release or reuse all primal arrays before reverse.
        fill!(u, NaN)
        fill!(opd, NaN)
        fill!(y, NaN)
        _, static, du, dopd = back(CRC.@thunk(seed))
        @test static isa CRC.NoTangent
        @test du ≈ complex.(re, im_part) rtol=tol
        @test dopd[1] isa CRC.NoTangent && dopd[3] isa CRC.NoTangent
        @test dopd[2] ≈ ds rtol=tol
        _, _, next_input, next_opd = back(-seed)
        @test next_input ≈ -du && next_opd[2] ≈ -dopd[2]
        @test all(z -> z isa CRC.AbstractZero, back(CRC.ZeroTangent()))
        @test_throws DimensionMismatch back(zeros(T, m, m + 1))
        @test_throws DimensionMismatch CRC.rrule(Optics.ghost_field, model, u, (nothing,))
        @test_throws ArgumentError Optics.ghost_field(model, u, (nothing, nothing, nothing))
    end
end

@testset "Frozen real response pullback" begin
    for T in (Float32, Float64), intensity in (true, false)
        field, faces, gaps, modes, _ = perturbed_plate(zeros(7), T)
        J = Optics.prepare_ghost_response(field, faces, gaps, modes[1:6]; intensity)
        x = T.(sin.(1:6))
        y, back = CRC.rrule(*, J, x)
        @test y == J * x
        w = T.(cos.(eachindex(y)))
        _, fixed, dx = back(CRC.@thunk(w))
        @test fixed isa CRC.NoTangent
        @test dx == J' * w
        @test last(back(Float64.(w))) ≈ dx
        @test last(back(CRC.ZeroTangent())) isa CRC.AbstractZero
    end
end

@testset "Independent screen slots and an unscreened field" begin
    λ = 650e-9
    u = fill(0.3 + 0.8im, 5, 5)
    s = fill(λ / 8, size(u))
    field = ghost_test_field(u, λ, 40e-6)
    face = Optics.OpticalInterface(ideal=true, opd_m=s)
    model = Optics.prepare_ghost_paths(field, (face, face), (Optics.OpticalLayer(1, 0),))
    y, back = CRC.rrule(Optics.ghost_field, model, u, (s, s))
    @test y ≈ im .* u
    _, _, du, ds = back(ones(size(u)))
    @test du ≈ fill(-im, size(u))
    @test ds[1] ≈ (-2π / λ) .* imag.(y)
    @test ds[1] ≈ ds[2] && ds[1] !== ds[2]
    @test_throws ArgumentError Optics.ghost_field(model, u, (s, Float32.(s)))
    @test_throws DimensionMismatch Optics.ghost_field(model, u[:, 1:2], (s, s))
    bare = Optics.prepare_ghost_paths(field, (Optics.OpticalInterface(),), ())
    output, identity_pullback = CRC.rrule(Optics.ghost_field, bare, u, (nothing,))
    @test output == u && output !== u
    @test identity_pullback(u)[3] == u
end
