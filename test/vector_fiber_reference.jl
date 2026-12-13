const VECTOR_FIBER_REFERENCE = TOML.parsefile(
    joinpath(@__DIR__, "reference_propagation", "vector_fiber_hcipy.toml"))

function vector_fixture_field(::Type{T}, kind, origin, values, prototype=values) where {T}
    storage = copyto!(similar(prototype, Complex{T}, (6, 5)), Complex{T}.(values))
    metadata = OpticalPlaneMetadata(kind, storage;
        coordinate_domain=MetricCoordinates(), sampling=(0.17, 0.23), origin,
        spectral=MonochromaticChannel(700e-9), normalization=DimensionlessNormalization(),
        spatial_measure=CellIntegratedMeasure(), coherence=CoherentFieldCombination())
    return ElectricField(metadata, storage)
end

function vector_fixture_complex(case, key)
    return reshape(complex.(case[key * "_real"], case[key * "_imag"]), 6, 5)
end

function check_vector_reference(::Type{T}, to_device=identity) where {T}
    fixture = VECTOR_FIBER_REFERENCE["vector"]
    input = vector_fixture_complex(fixture, "input")
    origin = Tuple(fixture["origin"])
    pupil = vector_fixture_field(T, PupilPlane(), origin, input, to_device(input))
    phase = T[0.7 * (origin[1] + (i - 1) * 0.17) - 0.5 * (origin[2] + (j - 1) * 0.23) +
        0.03 for i in 1:6, j in 1:5]
    state = JonesVector(Complex{T}(0.4 + 0.1im), Complex{T}(-0.2 + 0.6im))
    initial = polarize!(JonesField(pupil), pupil, state)
    app = vector_apodizing_phase_plate(initial, to_device(phase); retardance_rad=T(2.96))
    out = prepare_vector_propagation(initial, app)
    result = propagate!(out)
    @test result === vector_propagation_output(out)
    atol = T === Float64 ? 3e-13 : 8e-6
    for (value, name) in zip(field_values(result), ("app_x", "app_y"))
        @test maximum(abs, Array(value) - vector_fixture_complex(fixture, name)) <= atol
    end

    focal = vector_fixture_field(T, FocalPlane(), origin, input, to_device(input))
    focal_input = polarize!(JonesField(focal), focal, state)
    vortex = vector_vortex(focal, 2; retardance_rad=T(2.96), center_xy=(0.12, 0.07))
    apply_jones!(focal_input, focal_input, vortex)
    for (value, name) in zip(field_values(focal_input), ("vortex_x", "vortex_y"))
        @test maximum(abs, Array(value) - vector_fixture_complex(fixture, name)) <= atol
    end

    ensemble = JonesEnsemble(pupil)
    stokes_input = StokesVector(T(1), T(0.24), T(-0.32), T(0.18))
    polarize!(ensemble, pupil, stokes_input)
    model = prepare_vector_propagation(ensemble, app, polarizer(T(0.43)))
    filtered = propagate!(model)
    products = stokes!(StokesMap(filtered), filtered)
    intensity = Optics.intensity!(IntensityMap(filtered), filtered)
    for (i, result) in enumerate(stokes_values(products))
        expected = reshape(fixture["stokes_$(i - 1)"], 6, 5)
        @test maximum(abs, Array(result) - expected) <= atol
    end
    @test Array(intensity_values(intensity)) ≈ Array(first(stokes_values(products)))

    @testset "Nearly axial polarization ($T)" begin
        # The weak component can disappear from I ± Q while U or V still
        # encodes its amplitude. Check both choices of the dominant axis.
        # Just above half an ulp, I − Q overestimates the weak power.
        boundary = nextfloat(sqrt(eps(T) / 2))
        for weak in (T(1e-3), complex(zero(T), T(1e-8)), boundary), swap in (false, true)
            e = swap ? JonesVector(weak, one(T)) : JonesVector(one(T), weak)
            s = StokesVector(e)
            c = CoherencyMatrix(s)
            @test c.xx ≈ abs2(e.x) rtol=16eps(T)
            @test c.yy ≈ abs2(e.y) rtol=16eps(T)
            @test c.xy ≈ e.x * conj(e.y) rtol=16eps(T)
            polarize!(ensemble, pupil, s)
            weak_axis = swap ? 1 : 2
            power = sum(abs2.(Array(field_values(mode)[weak_axis]))
                for mode in jones_modes(ensemble))
            @test power ≈ abs2(weak) .* abs2.(input) rtol=32eps(T)
        end
        mixed = StokesVector(one(T), one(T) - 16eps(T), 2sqrt(eps(T)), zero(T))
        @test CoherencyMatrix(mixed).yy == 8eps(T)
    end
end

function fiber_test_field(values, sampling; origin=nothing, λ=700e-9,
    spatial_measure=SpatialDensityMeasure(), coordinate_domain=MetricCoordinates())
    centering = map(Optics.axis_centering, size(values))
    origin = isnothing(origin) ? Optics.centered_grid_origin(size(values), sampling, centering) : origin
    metadata = OpticalPlaneMetadata(FocalPlane(), values; coordinate_domain,
        sampling, origin, spectral=MonochromaticChannel(λ),
        normalization=DimensionlessNormalization(),
        spatial_measure, coherence=CoherentFieldCombination())
    return ElectricField(metadata, values)
end

function check_fiber_reference(::Type{T}, to_device=identity) where {T}
    fixture = VECTOR_FIBER_REFERENCE["fiber"]
    vector = VECTOR_FIBER_REFERENCE["vector"]
    origin = Tuple(vector["origin"])
    input = Complex{T}.(vector_fixture_complex(vector, "input"))
    weights = reshape(fixture["weights"], 6, 5)
    state = JonesVector(Complex{T}(0.4 + 0.1im), Complex{T}(-0.2 + 0.6im))
    source = fiber_test_field(to_device(input), (0.17, 0.23); origin, spatial_measure=PointSampledMeasure())
    field = polarize!(JonesField(source), source, state)
    gaussian = GaussianFiberMode(0.315; center_m=(0.14, -0.11))
    coupler = prepare_fiber_coupling(field, gaussian; quadrature_weights=weights)
    injected = couple!(coupler)
    @test injected === fiber_output(coupler)
    @test wavelength(injected) == 700e-9
    tol = T === Float64 ? 3e-13 : 8e-6
    @test maximum(abs, vec(Array(modal_amplitudes(injected))) -
        complex.(fixture["gaussian_real"], fixture["gaussian_imag"])) <= tol

    modes = Array{ComplexF64}(undef, 6, 5, 2)
    for j in 1:5, i in 1:6
        x = origin[1] + (i - 1) * 0.17
        y = origin[2] + (j - 1) * 0.23
        modes[i, j, 1] = (x < 0) * cis(0.9y)
        modes[i, j, 2] = (x > 0) * cis(-1.1x)
    end
    sampled = SampledFiberModes(plane_metadata(source), modes)
    @test_throws InvalidConfiguration prepare_fiber_coupling(field, sampled)
    mixer = ComplexF64[1 im; im 1] / sqrt(2)
    lantern = PhotonicLantern(sampled, mixer)
    @test_throws InvalidConfiguration PhotonicLantern(sampled, 1.01mixer)
    prepared = prepare_fiber_coupling(field, sampled; quadrature_weights=weights)
    prepared_lantern = prepare_fiber_coupling(field, lantern; quadrature_weights=weights)
    direct = couple!(prepared)
    ports = couple!(prepared_lantern)
    for (amplitudes, key) in ((direct, "modal"), (ports, "lantern"))
        expected = complex.(fixture[key * "_real"], fixture[key * "_imag"])
        @test maximum(abs, vec(Array(modal_amplitudes(amplitudes))) - expected) <= tol
    end
    output = to_device(fill(T(NaN), 2))
    in_power = sum(Array(modal_power!(output, direct)))
    @test sum(Array(modal_power!(output, ports))) ≈ in_power
    @test in_power <= sum(abs2.(input) .* weights) * (abs2(state.x) + abs2(state.y))
    fill!(modal_amplitudes(ports), Complex{T}(NaN))
    @test couple!(prepared_lantern) === ports
    @test all(isfinite, Array(modal_amplitudes(ports)))
end

# A displaced singularity is still on a grid point even if the subtraction
# of two absolute coordinates leaves a one-ulp residual.
function check_vortex_centers(storage)
    dx, λ = 3.8e-7, 700e-9
    center = -2.89dx
    values = zeros(ComplexF64,5,5)
    values[3,3] = 1
    function plane(kind)
        samples = storage(values)
        md = OpticalPlaneMetadata(kind,samples; coordinate_domain=MetricCoordinates(),
            sampling=(dx,dx), origin=(center-2dx,-2dx), spectral=MonochromaticChannel(λ),
            normalization=DimensionlessNormalization(), spatial_measure=CellIntegratedMeasure(),
            coherence=CoherentFieldCombination())
        return ElectricField(md,samples)
    end
    focal = plane(FocalPlane())
    pupil = plane(PupilPlane())
    pitch = λ/(5dx)
    plan = Optics.MatrixFourierPlan(pupil; dimensions=(1,1), sampling=(pitch,pitch))
    for (offset,expected) in ((0.,0.),(1e-9dx,1.))
        location = (center+offset,0.)
        vortex = vector_vortex(focal,2; retardance_rad=π,center_xy=location)
        output = polarize!(JonesField(focal),focal,JonesVector(1.,0.))
        apply_jones!(output,output,vortex)
        x, y = Array.(field_values(output))
        @test sum(abs2,x)+sum(abs2,y) ≈ expected atol=1e-14

        nuller = prepare_vortex_fiber_nulling(pupil,plan,GaussianFiberMode(1.),2;
            center_m=location,focal_length_m=1.)
        # One normalized output mode samples the DC field of the single
        # illuminated input cell. The complete dual grid would have 25 cells.
        @test abs(only(Array(modal_amplitudes(couple!(nuller))))) ≈ expected/5 atol=1e-14
    end
end
