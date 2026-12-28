# Boom et al., Sensors 21 (2021) 2566, https://doi.org/10.3390/s21072566
# Effective areas are totals over both sides. Table 1 lists the exposed
# areas on just the positive axes but already counts all gap surfaces.
const air = (molar_mass_kg_mol=0.02897, collision_diameter_m=3.7e-10, mole_fraction=1)
const helium = (molar_mass_kg_mol=0.004003, collision_diameter_m=2.6e-10, mole_fraction=1)
const chamber = (model=:squeeze_film, temperature_k=300, pressure_pa=10, components=air)
# Effective lengths from Fig. 4 air escape times (~0.300, 0.302, 1.045 µs)
# times 468.3 m/s. Neither Table 2 drag nor measured Q is used for the fit.
const transducer = (effective_mass_kg=12.7e-6, characteristic_length_m=8e-6,
    normal_area_m2=2 * 1.26e-5, tangential_area_m2=2 * (6.42e-6 + 2.50e-5),
    gaps=((area_m2=9.51e-6, gap_m=8e-6, escape_length_m=140.5e-6),
        (area_m2=9.51e-6, gap_m=20e-6, escape_length_m=141.6e-6),
        (area_m2=1.23e-6, gap_m=52e-6, escape_length_m=489e-6)))

drag(gas=chamber, geometry=transducer; f=183.3) =
    O.gas_damping(gas, geometry; natural_frequency_hz=f)

@testset "Molecular drag and published transducer ring-down" begin
    # Table 2 gives predicted components in units of 10⁻⁶ kg/s.
    # Check them separately from the experiment.
    total = drag()
    @test total.kinetic_kg_s ≈ 2.08e-6 rtol=0.005
    @test total.kinetic_kg_s + total.squeeze_kg_s ≈ 7.34e-6 rtol=0.005
    for (gap, expected) in zip(transducer.gaps, (3.57e-6, 1.44e-6, 0.25e-6))
        part = drag(chamber, merge(transducer, (; gaps=gap)))
        @test part.squeeze_kg_s ≈ expected atol=0.015e-6
    end

    # Approximate measured marker centres from Fig. 5 (log axes, mbar
    # converted to Pa). Stop at 10 Pa so even the 52 µm gap has Kn > 10.
    # Allow 20% relative to the measurement for model error and digitization.
    air_q = ((0.002, 222400), (0.003, 216800), (0.014, 182000), (0.026, 161900),
        (0.052, 124900), (0.079, 102300), (0.13, 79590), (0.246, 51980),
        (0.51, 29700), (0.762, 21090), (1.49, 11270), (3.0, 5778), (5.06, 3501),
        (6.02, 2913), (7.17, 2506), (8.0, 2286), (8.99, 2017), (9.97, 1809))
    helium_q = ((0.001, 229900), (0.002, 233800), (0.011, 222400), (0.038, 189700),
        (0.087, 152700), (0.134, 130300), (0.308, 87980), (0.604, 55570),
        (1.21, 33110), (2.44, 17840), (5.03, 9071), (6.26, 7301), (7.12, 6282),
        (8.0, 5588), (9.05, 4889), (9.97, 4460))
    for (components, data) in ((air, air_q), (helium, helium_q))
        for (pressure_pa, observed) in data
            load = drag(merge(chamber, (; pressure_pa, components)))
            predicted = inv(1/230000 + 2 * load.damping_ratio)
            @test abs(predicted / observed - 1) < 0.20
        end
    end
end

@testset "Published gap displacement sweep" begin
    # Boom et al. Fig. 6, air at 5.5 Pa and 164 Hz. Negative and positive
    # measured Q at approximately equal offsets in µm, rounded from the
    # plot. The paper uses gas loss alone for this gas-dominated sweep.
    offsets = (0, 0.76, 1.53, 2.28, 3.07, 3.82, 4.60)
    negative = (3334, 3323, 3270, 3165, 3044, 2807, 2522)
    positive = (3334, 3302, 3249, 3155, 2986, 2789, 2457)
    # Interpolate Fig. 4 escape lengths for the narrow pair. Keep the
    # nominal lengths for the less sensitive 20 and 52 µm pairs.
    closing = (140.6, 141.4, 142.8, 144.8, 148.0, 153.2, 161.7)
    opening = (140.6, 140.3, 139.9, 139.6, 139.7, 139.8, 139.9)
    for i in eachindex(offsets)
        gaps = ntuple(6) do j
            g = transducer.gaps[cld(j, 2)]
            width = g.gap_m + (isodd(j) ? -1 : 1) * offsets[i]*1e-6
            distance = j == 1 ? closing[i]*1e-6 :
                j == 2 ? opening[i]*1e-6 : g.escape_length_m
            (; area_m2=g.area_m2/2, gap_m=width, escape_length_m=distance)
        end
        load = drag(merge(chamber, (; pressure_pa=5.5)), merge(transducer, (; gaps)); f=164)
        predicted = inv(2 * load.damping_ratio)
        for measured in unique((negative[i], positive[i]))
            @test abs(predicted / measured - 1) < 0.05
        end
    end
end

@testset "Mixture weighting, fidelity and flow limits" begin
    a = drag()
    he = drag(merge(chamber, (; components=helium)))
    @test a.min_knudsen ≈ 1.380649e-23 * 300 / (sqrt(2) * π * (3.7e-10)^2 * 10 * 52e-6)
    @test a.damping_ratio / he.damping_ratio ≈ 2.69 rtol=0.002
    mixture = (merge(air, (; mole_fraction=0.25)), merge(helium, (; mole_fraction=0.75)))
    mix = drag(merge(chamber, (; components=mixture, pressure_pa=1)))
    @test mix.damping_ratio ≈ 0.025a.damping_ratio + 0.075he.damping_ratio
    @test drag(merge(chamber, (; temperature_k=1200))).damping_ratio ≈ a.damping_ratio/2
    vacuum = drag(merge(chamber, (; pressure_pa=0)))
    @test iszero(vacuum.damping_ratio) && isinf(vacuum.min_knudsen)
    exposed = drag(merge(chamber, (; model=:kinetic)))
    @test exposed.kinetic_kg_s == a.kinetic_kg_s
    @test iszero(exposed.squeeze_kg_s)
    @test exposed.damping_ratio < a.damping_ratio
    @test_throws AOS.InvalidConfiguration drag(; f=20000)
    @test_throws AOS.InvalidConfiguration drag(merge(chamber, (; pressure_pa=20)))
    for bad in ((; components=(air, helium)), (; pressure_pa=-1), (; model=:unknown),
            (; temperature_k=0), (; components=()), (; components=(; air..., mole_fraction=true)),
            (; unknown=1), (; pressure_pa=NaN), (; pressure_pa=101325))
        @test_throws AOS.InvalidConfiguration drag(merge(chamber, bad))
    end
    for bad in ((; normal_area_m2=1e-8), (; gaps=()), (; effective_mass_kg=0),
            (; gaps=(; first(transducer.gaps)..., gap_m=-1)), (; tangential_area_m2=-1))
        @test_throws AOS.InvalidConfiguration drag(chamber, merge(transducer, bad))
    end
end

function test_gas_transients(T)
    # Independent damped step response. The first actuator sees twice the
    # gas drag per unit mass of the second, under the same step and baseline.
    f, dt = 250, 5e-5
    gap = (area_m2=1e-6, gap_m=8e-6, escape_length_m=140.5e-6)
    geometry = (normal_area_m2=2e-6, effective_mass_kg=1e-9,
        characteristic_length_m=8e-6, gaps=gap)
    mode = (shape=T[1, 0], natural_frequency_hz=f, damping_ratio=0.02, gas_geometry=geometry)
    opts = (sample_period_s=dt, natural_frequency_hz=f, damping_ratio=0.02,
        gas_geometry=merge(geometry, (; effective_mass_kg=2e-9)), settling_modes=mode)
    function step(t, ratio)
        x = 2π*f*t
        q = sqrt(1 - ratio^2)
        return 1 - exp(-ratio*x)*(cos(q*x) + ratio/q*sin(q*x))
    end
    for model in (:kinetic, :squeeze_film), pressure_pa in (0, 10)
        gas = merge(chamber, (; model, pressure_pa))
        r = O.prepare_dm_response(test_mirror(T); gas, opts...)
        O.set_command!(r, ones(T, 2))
        # SI drag per pascal using the molecular pressure law and 300 K air.
        v = sqrt(8 * 1.380649e-23 * 300 / (π * (0.02897 / 6.02214076e23)))
        c = 8e-6 * (1 + π/4) / (π*v)
        model === :squeeze_film && (c += 1e-6 * 140.5 / (8*v))
        ratio = pressure_pa*c / (4π*f*1e-9)
        for k in 1:64
            expected = [step(k*dt, 0.02 + ratio), step(k*dt, 0.02 + ratio/2)]
            fill!(O.surface_opd(r), T(NaN))
            @test O.advance_response!(r)[1:2] ≈ expected atol=(T === Float32 ? 2e-6 : 2e-12)
        end
        @test (@allocated O.advance_response!(r)) == 0
        O.reset_response!(r; equilibrate=true)
        @test O.advance_response!(r, 4)[1:2] ≈ [1, 1]
        O.reset_response!(r)
        @test iszero(O.surface_opd(r))
    end
    dm = test_mirror(T)
    @test_throws AOS.InvalidConfiguration O.prepare_dm_response(dm; opts...)
    @test_throws AOS.InvalidConfiguration O.prepare_dm_response(dm; gas=chamber,
        sample_period_s=dt)
    @test_throws AOS.InvalidConfiguration O.prepare_dm_response(dm; gas=chamber,
        sample_period_s=dt, settling_modes=merge(mode, (; gas_geometry=nothing)))
end

@testset "Gas-loaded mirror step responses" begin
    test_gas_transients(Float32)
    test_gas_transients(Float64)
end
