const room_air = merge(air, (; collision_diameter_m=3.8e-10, dynamic_viscosity_pa_s=1.81e-5))
const film_gas = (model=:reynolds, pressure_pa=101325, temperature_k=293.15, components=room_air)
const square_gap = (length_m=500e-6, width_m=500e-6, gap_m=13e-6)
const piston = (motion=:piston, effective_mass_kg=1e-7, gaps=square_gap)

# Independent Dirichlet eigenfunction expansion of the pressure Poisson
# equation on a rectangle. Translating faces excite odd sine modes. For
# tilt the displacement goes from -1 to 1 along the length.
function pressure_integral(a, b, tilt)
    eigen_sum = 0.0
    for j in 1:2:1024, i in (tilt ? 2 : 1):2:1024
        eigen_sum += inv((i*j)^2 * ((i/a)^2 + (j/b)^2))
    end
    return 64 * eigen_sum / π^6
end

@testset "Vented film pressure and gas mixture" begin
    for tilt in (false, true), (a, b) in ((5e-4, 5e-4), (3e-4, 5e-4), (5e-4, 3e-4))
        gap = (length_m=a, width_m=b, gap_m=13e-6)
        geometry = merge(piston, (; motion=tilt ? :tilt : :piston, gaps=gap))
        integrated = pressure_integral(a, b, tilt)
        for pressure_pa in (300, 10000, 101325)
            gas = merge(film_gas, (; pressure_pa))
            load = drag(gas, geometry; f=250)
            kn = 1.380649e-23 * 293.15 / (sqrt(2) * π * (3.8e-10)^2 * pressure_pa * gap.gap_m)
            viscosity = 1.81e-5 / (1 + 6.8636 * kn^0.9906)
            reference = 12 * viscosity * a * b * integrated / gap.gap_m^3
            @test load.min_knudsen ≈ kn
            @test load.kinetic_kg_s == 0
            @test load.squeeze_kg_s ≈ reference rtol=5e-8
            @test load.damping_ratio ≈ reference / (4π * 250 * 1e-7) rtol=5e-8
        end
    end
    # Independently evaluated Wilke shares for 70% air and 30% helium,
    # with the Li–Hughes correction and the double series above.
    components = (merge(room_air, (; mole_fraction=0.7)),
        merge(helium, (; mole_fraction=0.3, dynamic_viscosity_pa_s=1.96e-5)))
    gas = merge(film_gas, (; components, pressure_pa=1000))
    a = (length_m=3e-4, width_m=5e-4, gap_m=15e-6)
    b = (length_m=5e-4, width_m=3e-4, gap_m=15e-6)
    for (gaps, expected) in ((a, 1.07074682e-6), (b, 1.870569482e-6),
            ((a, b), 2.941316302e-6))
        geometry = merge(piston, (; motion=:tilt, gaps))
        @test drag(gas, geometry).squeeze_kg_s ≈ expected rtol=5e-8
        @test drag(merge(gas, (; components=reverse(components))), geometry) ==
            drag(gas, geometry)
    end
end

@testset "Reynolds flow and relaxation limits" begin
    @test iszero(drag(merge(film_gas, (; pressure_pa=0)), piston).damping_ratio)
    for bad in ((; components=air), (; pressure_pa=1),
            (; components=merge(room_air, (; dynamic_viscosity_pa_s=NaN))),
            (; components=merge(room_air, (; dynamic_viscosity_pa_s=false))))
        @test_throws AOS.InvalidConfiguration drag(merge(film_gas, bad), piston)
    end
    for bad in ((; motion=:unknown), (; effective_mass_kg=0), (; gaps=()),
            (; gaps=merge(square_gap, (; width_m=0))), (; gaps=merge(square_gap, (; gap_m=1e-4))),
            (; gaps=merge(square_gap, (; escape_length_m=1e-4))))
        @test_throws AOS.InvalidConfiguration drag(film_gas, merge(piston, bad))
    end
    # Slow pressure diffusion and a large spring contribution are separate limits.
    @test_throws AOS.InvalidConfiguration drag(merge(film_gas, (; pressure_pa=300)), piston;
        f=10000)
    @test_throws AOS.InvalidConfiguration drag(film_gas, merge(piston, (; effective_mass_kg=1e-9)))
end

@testset "Published silicon torsion mirror pressure sweeps" begin
    # Minikes et al., J. Micromech. Microeng. 15 (2005), Table 1 and Fig. 6.
    # https://doi.org/10.1088/0960-1317/15/9/019
    # Approximate (Torr, measured Q) from the square marker centres on log
    # axes, averaging repeats and treating the last points as atmospheric.
    # Only the low-pressure plateaus outside the model range set vacuum Q.
    # Use room-temperature air and the paper's nitrogen diameter estimate.
    wide = ((0.198, 6480), (0.405, 3585), (0.607, 2409), (0.797, 1965), (1.01, 1575),
        (1.99, 887), (3.94, 538), (5.93, 420), (8.03, 369), (9.87, 330),
        (20.1, 262), (39.7, 226), (760, 188))
    narrow = ((0.445, 1049), (0.608, 808), (0.748, 677), (1.50, 344), (3.01, 163),
        (4.57, 111), (6.03, 88.9), (7.42, 73.5), (14.9, 43.6), (29.8, 29.1),
        (45.3, 24.1), (760, 17.7))
    a, c = 500e-6, 30e-6
    # I / (a/2)^2 converts rigid-plate inertia to mass at the moving edge.
    mass = 2330 * a^2 * c * (1 + (c/a)^2) / 3
    for (gap_m, f, vacuum_q, measurements, worst, average) in (
            (28e-6, 13092.56, 15000, wide, 0.43, 0.27),
            (13e-6, 12824.87, 5200, narrow, 0.28, 0.16))
        geometry = (motion=:tilt, effective_mass_kg=mass, gaps=(length_m=a, width_m=a, gap_m))
        previous = Inf
        errors = Float64[]
        for (torr, observed) in measurements
            gas = merge(film_gas, (; pressure_pa=torr * 101325 / 760))
            predicted = inv(inv(vacuum_q) + 2 * drag(gas, geometry; f).damping_ratio)
            @test predicted < previous
            previous = predicted
            push!(errors, abs(predicted / observed - 1))
        end
        # Regression envelopes on these specific devices, not accuracy
        # promises for unknown mirrors. The 28 µm transitional Q is high.
        @test maximum(errors) < worst
        @test sum(errors) / length(errors) < average
        @test last(errors) < 0.16
    end
end

function test_film_surface(T)
    dt = 2e-5
    mode = (shape=T[1, 0], natural_frequency_hz=250, damping_ratio=0.02,
        gas_geometry=merge(piston, (; motion=:tilt)))
    r = O.prepare_dm_response(test_mirror(T); sample_period_s=dt, gas=film_gas,
        gas_geometry=piston, settling_modes=mode, natural_frequency_hz=250, damping_ratio=0.02)
    O.set_command!(r, T[1, -1])
    function step(t, damping)
        x = 2π*250*t
        q = sqrt(1 - damping^2)
        return 1 - exp(-damping*x) * (cos(q*x) + damping/q * sin(q*x))
    end
    # Independently integrated pressure series for the two shapes at 1 atm.
    for k in 1:80
        fill!(O.surface_opd(r), T(NaN))
        expected = [step(k*dt, 0.02+0.07352321091), -step(k*dt, 0.02+0.6681229475)]
        @test O.advance_response!(r)[1:2] ≈ expected atol=(T === Float32 ? 2e-6 : 2e-8)
    end
    @test (@allocated O.advance_response!(r)) == 0
    O.reset_response!(r)
    @test iszero(O.surface_opd(r))
    O.reset_response!(r; equilibrate=true)
    @test O.advance_response!(r, 4)[1:2] ≈ [1, -1]
end

@testset "Reynolds-loaded shared and modal surface" begin
    test_film_surface(Float32)
    test_film_surface(Float64)
end
