using AdaptiveOpticsSim.Optics
using LinearAlgebra, Random, Statistics

# The original two full GEMMs with identical actuator processing and support.
function dense_surface!(dm)
    Optics.prepare_actuator_commands!(dm)
    s = dm.state
    mul!(s.separable_tmp, s.separable_x, s.coefs_grid)
    mul!(s.opd, s.separable_tmp, s.separable_y_t)
    s.opd .*= Optics._separable_surface_support(s.modes)
    return s.opd
end

function compare_surface(T, n, m)
    tel = Telescope(; resolution=n, diameter=8.0, central_obstruction=0.13, T)
    dm = DeformableMirror(tel; n_act=m, mechanical_coupling=0.15, T)
    set_command!(dm, randn(MersenneTwister(75), T, m^2))
    expected = copy(dense_surface!(dm))
    fill!(surface_opd(dm), T(NaN))
    update_surface!(dm)
    error = norm(expected - surface_opd(dm)) / norm(expected)
    @assert error < 32eps(T)
    times = zeros(2, 101)
    for i in axes(times, 2), j in (isodd(i) ? (1, 2) : (2, 1))
        times[j, i] = 1e6 * @elapsed if j == 1
            dense_surface!(dm)
        else
            update_surface!(dm)
        end
    end
    bytes = @allocated update_surface!(dm)
    println(join((T, n, m, median.(eachrow(times))..., error, bytes), ','))
end

BLAS.set_num_threads(1)
println("precision,pupil,axis,dense_us,selected_us,relative_error,host_bytes")
for T in (Float64, Float32), (n, m) in ((512, 115), (480, 64), (240, 48),
        (1024, 201), (128, 16))
    compare_surface(T, n, m)
end
