function coronagraph_test_field(device, values;
    sampling=(0.02, 0.02), wavelength_m=700e-9, kind=PupilPlane(),
    coordinate_domain=MetricCoordinates(), kwargs...)
    storage = Backends.allocate_device_array(device, eltype(values), size(values)...)
    copyto!(storage, values)
    metadata = OpticalPlaneMetadata(kind, storage; coordinate_domain, sampling,
        spectral=MonochromaticChannel(wavelength_m),
        normalization=DimensionlessNormalization(), spatial_measure=CellIntegratedMeasure(),
        coherence=CoherentFieldCombination(), kwargs...)
    return ElectricField(metadata, storage)
end

function test_coronagraphy_core(device)
    @testset "Local coronagraph propagation ($T)" for T in (Float32, Float64)
        λ = 700e-9
        input = Complex{T}[1+i/8+im*j/4 for i in 1:3, j in 1:4]
        field = coronagraph_test_field(device, input; wavelength_m=λ)
        transmission = Complex{T}[cispi((i-j)/4) * (i+j)/8 for i in 1:3, j in 1:4]
        expected = transmission .* input
        plan = Optics.SampledTransmissionPlan(field, transmission)
        train = prepare_optical_train(field, plan)
        output = ElectricField(field, train)
        @test plane_metadata(output) == plane_metadata(field)
        field_values(output) .= T(NaN)
        fill!(transmission, 0)
        @test propagate!(output, field, train) === output
        @test Array(field_values(output)) ≈ expected rtol=8eps(T)
        @test propagate!(field, field, train) === field
        @test Array(field_values(field)) ≈ expected rtol=8eps(T)

        amplitudes = ones(T, 3, 4)
        opd = [λ * (i-j)/8 for i in 1:3, j in 1:4]
        for wavelength in (λ, 2λ)
            field = coronagraph_test_field(device, input; wavelength_m=wavelength)
            plan = Optics.SampledTransmissionPlan(field, amplitudes; opd_m=opd)
            train = prepare_optical_train(field, plan)
            output = ElectricField(field, train)
            propagate!(output, field, train)
            expected = input .* exp.(2π * im .* opd ./ wavelength)
            @test Array(field_values(output)) ≈ expected rtol=8eps(T)
        end

        # The second field has a known non-rejected component orthogonal to b.
        b = zeros(Complex{T}, 3, 4)
        b[1, 1] = 1
        b[3, 2] = im
        orthogonal = copy(b)
        orthogonal[3, 2] = -im
        input = (2 - im) .* b .+ (1 + im) .* orthogonal
        field = coronagraph_test_field(device, input)
        plan = Optics.PerfectCoronagraphPlan(field, b)
        train = prepare_optical_train(field, plan)
        output = ElectricField(field, train)
        propagate!(output, field, train)
        expected = (1 + im) .* orthogonal
        @test Array(field_values(output)) ≈ expected rtol=16eps(T)
        @test abs(dot(b, Array(field_values(output)))) <= 16eps(T)
        copyto!(field_values(field), (im - 1) .* b)
        propagate!(output, field, train)
        @test maximum(abs, Array(field_values(output))) <= 16eps(T)
        copyto!(field_values(field), expected)
        propagate!(field, field, train)
        @test Array(field_values(field)) ≈ expected rtol=16eps(T)

        @test_throws DimensionMismatchError Optics.SampledTransmissionPlan(field, ones(4, 3))
        @test_throws InvalidConfiguration Optics.SampledTransmissionPlan(field, fill(1.1, 3, 4))
        @test_throws InvalidConfiguration Optics.SampledTransmissionPlan(field, fill(1+im, 3, 4))
        @test_throws InvalidConfiguration Optics.SampledTransmissionPlan(field, amplitudes; opd_m=fill(Inf, 3, 4))
        @test_throws InvalidConfiguration Optics.PerfectCoronagraphPlan(field, zeros(3, 4))
    end
    return nothing
end
