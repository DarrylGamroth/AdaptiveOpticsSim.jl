test_sampled_fourier(Array)
test_fourier_sampling(Array)
test_field_response(Array)
test_nonlinear_response()

@testset "Photometry with a finite reference and masked detector" begin
    a = ones(5,5)
    a[2,3] = 4
    ref = contrast_map(fill(2.,5,5))
    image(x, y=ref) = Optics.ContrastImage(x,y;
        incident_power=50, diameter_m=650e-9, wavelength_m=650e-9)
    c = image(contrast_map(a))
    @test Optics.raw_contrast(c) == a/2
    @test Optics.photometry(c).throughput ≈ 28/50
    @test Optics.photometry(c; outer=0.5, center=(-1,0)).throughput ≈ 4/50
    @test Optics.photometry(c; mask=0.5 .* (a .> 1)).energy == 2
    @test Optics.contrast_profile(c,[0,1,2]) ≈ [0.5,11/16]
    inv = image(contrast_map(a; sign=-1),contrast_map(ref.values; sign=-1))
    @test Optics.photometry(inv; outer=0.5,center=(1,0)).energy == 4
    uniform = image(contrast_map(ones(5,5)))
    circle = Optics.photometry(uniform; outer=1.6,subsamples=128)
    # The uncertain area is bounded by one subcell diagonal around the edge.
    @test abs(circle.energy - π*1.6^2) < 2π*1.6*sqrt(2)/128
    @test_throws InvalidConfiguration Optics.photometry(c; inner=5,outer=8)
    @test_throws InvalidConfiguration Optics.photometry(c; mask=fill(2,5,5))
    @test_throws InvalidConfiguration image(contrast_map(a,640e-9))
    @test_throws InvalidConfiguration image(contrast_map(a; sign=-1))
    @test_throws InvalidConfiguration image(contrast_map(a),contrast_map(zeros(5,5)))
    @test_throws InvalidConfiguration image(contrast_map(-a))
    weights = (0.25,0.75)
    broad = Optics.ContrastImage((contrast_map(a),contrast_map(2a,850e-9)),
        (ref,contrast_map(3ref.values,850e-9)); weights,incident_power=(50,100),
        diameter_m=650e-9,wavelength_m=650e-9)
    @test Optics.raw_contrast(broad) ≈ 1.75a / 5
    @test Optics.photometry(broad).throughput ≈ 28/50
    intervals = Optics.working_angles(0:4,[0.,0.8,0.6,0.2,0.6];threshold=0.4)
    @test intervals[1].inner ≈ 0.5
    @test intervals[1].outer ≈ 2.5
    @test intervals[2].inner ≈ 3.5
    @test ismissing(intervals[2].outer)
    @test_throws InvalidConfiguration Optics.working_angles([1,1],[0,1];threshold=0.5)
end

@testset "HCIPy contrast and tilted crop throughput" begin
    refs = TOML.parsefile(joinpath(@__DIR__, "..", "reference_propagation", "field_response.toml"))
    for c in refs["cases"]
        λ = c["wavelength"]
        f, model, a, _ = hci_fixture(Array,Float64,λ)
        function cell_map()
            out = Optics.propagate!(ElectricField(f,model),f,model)
            md = out.metadata
            samples = abs2.(out.values)
            return IntensityMap(OpticalPlaneMetadata(FocalPlane(), samples;
                md.coordinate_domain, md.sampling, md.origin, md.spectral, md.normalization,
                md.spatial_measure, coherence=IncoherentIntensityAddition()), samples)
        end
        tilted = cell_map()
        fill!(f.values,1)
        phot = Optics.photometry(Optics.ContrastImage(tilted,cell_map();
            diameter_m=0.015,wavelength_m=λ,incident_power=sum(abs2,a)))
        @test phot.contrast ≈ c["mean_contrast"] rtol=2e-12
        @test phot.throughput ≈ c["crop_throughput"] rtol=2e-12
    end
end

@testset "Physical probes retain applied settings and restore the operating point" begin
    command = [0.25, -0.5]
    base = copy(command)
    apply!(request) = (command .= clamp.(request, -1, 1))
    expose!(out) = (out .= abs2.(command))
    positive = [0.25 1.0; 0.5 0.25]
    obs = Calibration.pairwise_observations(expose!, apply!, command, positive, -positive;
        samples=2)
    @test obs.restored_command == obs.baseline == base
    @test obs.positive_command == [0.5 1.0; 0.0 -0.25]
    @test obs.negative_command == [0.0 -0.75; -1.0 -0.75]
    @test obs.positive_intensity == abs2.(obs.positive_command)
    @test obs.negative_intensity == abs2.(obs.negative_command)
    @test command == base
    @test_throws ErrorException Calibration.pairwise_observations(
        _ -> error("detector failed"), apply!, base, positive, -positive; samples=2)
    @test command == base

    # First-order settling does not rewind to baseline on a single request.
    settle!(request) = (command .= (command .+ request) ./ 2)
    lag = Calibration.pairwise_observations(expose!, settle!, base, positive, -positive;
        samples=2)
    @test lag.restored_command == command == (lag.negative_command[:,end] + base)/2
    @test lag.restored_command != lag.baseline
end

@testset "Registered actuator derivatives and independent products" begin
    tel = Telescope(resolution=8, diameter=1.6, central_obstruction=0.0)
    dm = DeformableMirror(tel; n_act=3, influence_width=0.35)
    field = sampled_pupil(ones(ComplexF64,8,8); pitch=(0.2,0.2))
    model = FraunhoferPropagation(field)
    o = Optics.prepare_field_response(field, model, Optics.OPDPerturbation)
    @test_throws InvalidConfiguration Optics.linearize(o, dm; max_bytes=1)
    a, b = Optics.linearize(o, dm), Optics.linearize(o, dm)
    fill!(a.reference.values,0)
    @test norm(b.reference.values) ≈ 8
    wrong = sampled_pupil(ones(ComplexF64,8,8); pitch=(0.4,0.4))
    registration = Optics.prepare_field_response(wrong, FraunhoferPropagation(wrong),
        Optics.OPDPerturbation)
    @test_throws InvalidConfiguration Optics.linearize(registration,dm)
end

include("../bounded_optics.jl")
BoundedOpticsTests.exercise(Array, AdaptiveOpticsSim.Backends.CPUBackend())
