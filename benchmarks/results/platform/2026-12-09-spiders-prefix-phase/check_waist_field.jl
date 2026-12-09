using AdaptiveOpticsSim, Proper, LinearAlgebra, Test
const OpticsExt = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
BLAS.set_num_threads(1)
function check_waist_field(T, n, sign)
    distance = T(sign * 0.013)
    input = Complex{T}[complex(sin(T(0.2i + 0.1j)), cos(T(0.1i - 0.3j))) for i in 1:n,j in 1:n]
    wave() = WaveFront(copy(input), T(1.55e-6), T(4e-5), zero(T), one(T))
    ordinary, prepared = wave(), wave()
    ordinary.reference_surface = prepared.reference_surface = Proper.SPHERICAL
    ordinary.z_w0_m = prepared.z_w0_m = distance
    Proper.prop_stw(ordinary, distance, RunContext(ordinary))
    ctx = RunContext(prepared)
    p = Proper.prepare_propagation(prepared, distance, ctx; kind=:stw)
    copyto!(p.field, input)
    prepared.field = p.field
    step = OpticsExt.PreparedWaistStep(p, OpticsExt._wavefront_geometry(ordinary))
    OpticsExt._train_optic!(prepared, step, nothing, ctx, nothing)
    field_error = norm(prepared.field - ordinary.field) / norm(ordinary.field)
    energy_error = abs(sum(abs2, prepared.field) / sum(abs2, input) - 1)
    @test field_error <= 32eps(T)
    @test energy_error <= 32eps(T)
    @test OpticsExt._wavefront_geometry(prepared) == OpticsExt._wavefront_geometry(ordinary)
    println((; T, n, sign, field_error, energy_error))
end
@testset "Prepared spherical-to-waist field" begin
    for T in (Float32, Float64), n in (15,16), sign in (-1,1)
        check_waist_field(T, n, sign)
    end
end
