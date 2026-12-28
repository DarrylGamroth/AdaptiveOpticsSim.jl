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

# Independent double expansion in both dimensions. Bisect the even or odd
# Robin boundary equation and project the physical motion by direct integrals.
function channel_modes(side, height, kn, tilt)
    aspect = side / height
    inv_d = 2 * kn / sqrt(π)
    extension = (8 / (3π)) * (1 + 2.471 * inv_d^0.659) /
        (1 + sqrt(inv_d) / (2 * aspect^0.238))
    edge = height * extension / 2
    return map((tilt ? 2 : 1):2:512) do n
        lo, hi = (n - 1) * π / 2, n * π / 2
        for _ in 1:55
            x = (lo + hi) / 2
            k = 2 * x / side
            bc = tilt ? sin(x) + edge * k * cos(x) : cos(x) - edge * k * sin(x)
            if isodd((n - 1) ÷ 2) == (bc < 0)
                lo = x
            else
                hi = x
            end
        end
        x = (lo + hi) / 2
        norm = 1/2 + (tilt ? -1 : 1) * sin(2x) / (4x)
        projection = tilt ? (sin(x) / x - cos(x)) / x : sin(x) / x
        ((2x / side)^2, projection^2 / norm)
    end
end

@testset "Channel viscosity and finite edge pressure" begin
    for tilt in (false, true), (a, b) in ((5e-4, 5e-4), (2e-4, 7e-4), (7e-4, 2e-4))
        h = 13e-6
        gap = (length_m=a, width_m=b, gap_m=h)
        geometry = merge(piston, (; motion=tilt ? :tilt : :piston, gaps=gap))
        for pressure_pa in (50, 300, 10000, 101325)
            gas = merge(film_gas, (; model=:reynolds_edge, pressure_pa))
            kn = 1.380649e-23 * 293.15 / (sqrt(2) * π * (3.8e-10)^2 * pressure_pa * h)
            xs = channel_modes(a, h, kn, tilt)
            ys = channel_modes(b, h, kn, false)
            shape = sum(u * v / (i + j) for (i, u) in xs for (j, v) in ys)
            viscosity = 1.81e-5 / (1 + 9.638 * kn^1.159)
            reference = 12 * viscosity * a * b * shape / h^3
            load = drag(gas, geometry; f=250)
            @test load.min_knudsen ≈ kn
            @test load.squeeze_kg_s ≈ reference rtol=5e-8
            @test load.damping_ratio ≈ reference / (4π * 250 * 1e-7) rtol=5e-8
        end
    end

    gas = merge(film_gas, (; model=:reynolds_edge, pressure_pa=300))
    @test iszero(drag(merge(gas, (; pressure_pa=0)), piston).damping_ratio)
    @test_throws AOS.InvalidConfiguration drag(merge(gas, (; pressure_pa=1)), piston)
    # The slowest Robin mode puts the cutoff at 8968 Hz. Using a zero
    # perimeter pressure in the guard would incorrectly allow 10460 Hz.
    @test drag(gas, piston; f=8900).damping_ratio > 0
    @test_throws AOS.InvalidConfiguration drag(gas, piston; f=9000)
    @test_throws AOS.InvalidConfiguration drag(gas, merge(piston, (; effective_mass_kg=5e-9)))
    components = (merge(room_air, (; mole_fraction=0.7)),
        merge(helium, (; mole_fraction=0.3, dynamic_viscosity_pa_s=1.96e-5)))
    mixed = merge(gas, (; components))
    @test drag(mixed, piston) == drag(merge(mixed, (; components=reverse(components))), piston)
    split = map(x -> merge(room_air, (; mole_fraction=x)), (0.3, 0.7))
    @test drag(merge(gas, (; components=split)), piston).damping_ratio ≈
        drag(gas, piston).damping_ratio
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
        ambient = Float64[]
        channel = Float64[]
        edge_q = Inf
        for (torr, observed) in measurements
            gas = merge(film_gas, (; pressure_pa=torr * 101325 / 760))
            predicted = inv(inv(vacuum_q) + 2 * drag(gas, geometry; f).damping_ratio)
            @test predicted < previous
            previous = predicted
            push!(errors, abs(predicted / observed - 1))
            edge = drag(merge(gas, (; model=:reynolds_edge)), geometry; f)
            previous_q = edge_q
            edge_q = inv(inv(vacuum_q) + 2 * edge.damping_ratio)
            @test edge_q < previous_q
            if 0.1 <= edge.min_knudsen <= 10
                # Relative error in total damping ζ = 1/(2Q).
                push!(ambient, abs(observed / predicted - 1))
                push!(channel, abs(observed / edge_q - 1))
            end
        end
        # Regression envelopes on these specific devices, not accuracy
        # promises for unknown mirrors. The 28 µm transitional Q is high.
        @test maximum(errors) < worst
        @test sum(errors) / length(errors) < average
        @test last(errors) < 0.16
        @test length(channel) == 10
        @test sum(channel) < sum(ambient) / 2
        @test sum(channel) / length(channel) < 0.075
        @test maximum(channel) < 0.12
        # At atmospheric pressure the edge model overpredicts damping
        # for the wide gap. Do not switch the ambient model automatically.
        @test abs(last(measurements)[2] / edge_q - 1) < 0.21

        # Use the nearest lower pressure in slip flow, chosen by pressure
        # alone. Only score the 760 Torr measurement after predicting.
        function estimate_atmosphere(point)
            return O.continuum_damping(geometry; natural_frequency_hz=f,
                temperature_k=293.15, components=room_air, pressure_pa=101325,
                vacuum_damping_ratio=0.5/vacuum_q, reference_pressure_pa=point[1]*101325/760,
                reference_damping_ratio=0.5/point[2])
        end
        estimate = estimate_atmosphere(measurements[end-1])
        observed_q = last(measurements)[2]
        error = abs(2 * observed_q * estimate.damping_ratio - 1)
        @test error < 0.03
        @test error <= abs(observed_q / edge_q - 1) + 1e-14
        if gap_m == 28e-6
            @test !estimate.clipped
            @test 0 < estimate.edge_weight < 1
            # Sensitivity to the other eligible slip-flow reference.
            earlier = estimate_atmosphere(measurements[end-2])
            @test abs(2 * observed_q * earlier.damping_ratio - 1) < 0.065
        else
            @test estimate.clipped
            @test estimate.edge_weight == 1
            @test estimate.reference_residual < 0
        end
    end
end

function test_film_surface(T, gas, tilt_loss, piston_loss)
    dt = 2e-5
    mode = (shape=T[1, 0], natural_frequency_hz=250, damping_ratio=0.02,
        gas_geometry=merge(piston, (; motion=:tilt)))
    r = O.prepare_dm_response(test_mirror(T); sample_period_s=dt, gas,
        gas_geometry=piston, settling_modes=mode, natural_frequency_hz=250, damping_ratio=0.02)
    O.set_command!(r, T[1, -1])
    function step(t, damping)
        x = 2π*250*t
        q = sqrt(1 - damping^2)
        return 1 - exp(-damping*x) * (cos(q*x) + damping/q * sin(q*x))
    end
    # Independently integrated pressure series for the two shapes.
    for k in 1:80
        fill!(O.surface_opd(r), T(NaN))
        expected = [step(k*dt, 0.02+tilt_loss), -step(k*dt, 0.02+piston_loss)]
        @test O.advance_response!(r)[1:2] ≈ expected atol=(T === Float32 ? 2e-6 : 2e-8)
    end
    @test (@allocated O.advance_response!(r)) == 0
    O.reset_response!(r)
    @test iszero(O.surface_opd(r))
    O.reset_response!(r; equilibrate=true)
    @test O.advance_response!(r, 4)[1:2] ≈ [1, -1]
end

@testset "Reynolds-loaded shared and modal surface" begin
    gas = merge(film_gas, (; model=:reynolds_edge, pressure_pa=300))
    for T in (Float32, Float64)
        test_film_surface(T, film_gas, 0.07352321091, 0.6681229475)
        test_film_surface(T, gas, 0.006167512311, 0.05100239334)
    end
end

@testset "Continuum prediction and total mirror loss" begin
    inputs = (; natural_frequency_hz=250, temperature_k=293.15, components=room_air,
        vacuum_damping_ratio=0.02, pressure_pa=101325, reference_pressure_pa=10000,
        reference_damping_ratio=0.55)
    estimate = O.continuum_damping(piston; inputs...)
    # Independent square piston double sums at the two operating points.
    function endpoints(p)
        a, h = 5e-4, 13e-6
        kn = 1.380649e-23 * 293.15 / (sqrt(2) * π * (3.8e-10)^2 * p * h)
        modes = channel_modes(a, h, kn, false)
        shape = sum(u * v / (i + j) for (i, u) in modes for (j, v) in modes)
        scale = 12 * 1.81e-5 * a^2 / (h^3 * 4π * 250 * 1e-7)
        return (0.02 + scale * pressure_integral(a, a, false) / (1 + 6.8636 * kn^0.9906),
            0.02 + scale * shape / (1 + 9.638 * kn^1.159))
    end
    low, high = endpoints(10000)
    a, b = endpoints(101325)
    w = (0.55 - low) / (high - low)
    expected = (1 - w) * a + w * b
    @test estimate.edge_weight ≈ w rtol=5e-8
    @test estimate.damping_ratio ≈ expected rtol=5e-8
    @test !estimate.clipped && iszero(estimate.reference_residual)
    for (measured, bound, target) in ((0.45, low, a), (0.7, high, b))
        clipped = O.continuum_damping(piston; inputs..., reference_damping_ratio=measured)
        @test clipped.clipped
        @test clipped.reference_residual ≈ bound - measured rtol=5e-8
        @test clipped.damping_ratio ≈ target rtol=5e-8
    end
    for bad in ((; pressure_pa=15000), (; pressure_pa=10000), (; reference_pressure_pa=300),
            (; reference_pressure_pa=80000), (; reference_damping_ratio=0.02),
            (; reference_damping_ratio=NaN), (; vacuum_damping_ratio=false),
            (; components=air))
        @test_throws AOS.InvalidConfiguration O.continuum_damping(piston; merge(inputs, bad)...)
    end
    # Min Kn passes, but the narrower film lies outside slip at the reference.
    gaps = (square_gap, merge(square_gap, (; gap_m=5e-6)))
    @test_throws AOS.InvalidConfiguration O.continuum_damping(merge(piston, (; gaps)); inputs...)
    mixed = (merge(room_air, (; mole_fraction=0.99)),
        merge(helium, (; mole_fraction=0.01, dynamic_viscosity_pa_s=1.96e-5)))
    # At 10 kPa both species are in slip. At 8 kPa their Kn are 0.060 and 0.114.
    @test O.continuum_damping(piston; inputs..., components=mixed).damping_ratio > 0
    @test_throws AOS.InvalidConfiguration O.continuum_damping(piston; inputs...,
        components=mixed, reference_pressure_pa=8000)

    r = O.prepare_dm_response(test_mirror(Float64); sample_period_s=0.001,
        natural_frequency_hz=250, damping_ratio=estimate.damping_ratio)
    O.set_command!(r, [1.0, -1.0])
    q = sqrt(1 - expected^2)
    step = 1 - exp(-expected*π/2) * (cos(q*π/2) + expected/q * sin(q*π/2))
    @test O.advance_response!(r)[1:2] ≈ [step, -step] rtol=1e-7
end
