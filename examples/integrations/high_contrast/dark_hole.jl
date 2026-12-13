# Two physical reflective surfaces separated by a periodic Fresnel relay.
# See README.md for the signed probe convention and independent HCIPy check.
using AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.Calibration
using AdaptiveOpticsSim.Detectors, Random
import AdaptiveOpticsCalibration
using AdaptiveOpticsCalibration: prepare, process
using AdaptiveOpticsCalibration.FocalPlaneWavefrontControl
using LinearAlgebra, Statistics, Test, TOML

const D = 1.6e-3
const λ₀ = 650e-9
const n = 12
const separation = D^2 / (16λ₀)
const control_pixels = [CartesianIndex(5,7), CartesianIndex(9,7)]

function entrance(λ)
    a = ones(ComplexF64,n,n)
    md = OpticalPlaneMetadata(PupilPlane(), a; coordinate_domain=MetricCoordinates(),
        sampling=(D/n,D/n), spectral=MonochromaticChannel(λ),
        normalization=DimensionlessNormalization(), spatial_measure=CellIntegratedMeasure(),
        coherence=CoherentFieldCombination())
    return ElectricField(md, a)
end

function make_relay(λ; z=separation, sampling_wavelength=λ)
    start = entrance(λ)
    forward = FresnelPropagation(start; distance_m=z)
    mid = ElectricField(start, forward)
    back = FresnelPropagation(mid; distance_m=-z, output_kind=PupilPlane())
    # The DC sample is at (7,7). Sample the ±2 cycles/aperture speckles
    # separately in each resolved band, with one shared physical command.
    pitch = sampling_wavelength/D
    focus = Optics.MatrixFourierPlan(start; dimensions=(n,n), sampling=(pitch,pitch),
        center=(-pitch/2,-pitch/2))
    nuller = Optics.PerfectCoronagraphPlan(start, ones(n,n))
    suffix = prepare_optical_train(mid, back, nuller, focus)
    image = ElectricField(mid, suffix)
    x = [(i-(n+1)/2)/n for i in 1:n, j in 1:n]
    c, s = cospi.(4x), sinpi.(4x)
    ripple = (1 .+ .008c .+ .004s) .* cis.((λ₀/λ) .* (.011c .- .006s))
    return (; start, mid, image, forward, suffix, c, s, ripple, λ,
        peak=n*sampling_wavelength/λ, companion=cispi.((6sampling_wavelength/λ).*x))
end

function focal_field(p, command; aberrated=true, companion=false)
    u, v = field_values(p.start), field_values(p.mid)
    # Commands are nm of surface sag. Reflection doubles the optical path.
    k = 4π*1e-9 / p.λ
    @. u = cis(k * (command[1]*p.c + command[2]*p.s))
    aberrated && (u .*= p.ripple)
    companion && (u .*= p.companion)
    propagate!(p.mid, p.start, p.forward)
    @. v *= cis(k * (command[3]*p.c + command[4]*p.s))
    propagate!(p.image, p.mid, p.suffix)
    # HCIPy retains the ideal lens phase. Normalize by the clear peak at this pitch.
    return field_values(p.image) .* (-im/p.peak)
end

function response(p)
    # Differentiate at the unaberrated flat settings. DM2 is in its own
    # Fresnel plane and receives only the remaining propagation suffix.
    fill!(field_values(p.start), 1)
    propagate!(p.mid, p.start, p.forward)
    modes = 1e-9 .* hcat(vec(p.c), vec(p.s))
    function columns(incident, system)
        owner = Optics.prepare_field_response(incident, system, Optics.SurfaceDisplacement)
        r = Optics.linearize(owner, modes)
        indices = LinearIndices((n,n))[control_pixels]
        return (-im/p.peak) .* r.response[indices,:]
    end
    whole = prepare_optical_train(p.start, p.forward, p.suffix)
    return hcat(columns(p.start, whole), columns(p.mid, p.suffix))
end

function push_pull(p, h)
    pokes = Matrix(h*I, 4, 4)
    sampled(q) = focal_field(p,q; aberrated=false)[control_pixels]
    return hcat([(sampled(q)-sampled(-q))/(2h) for q in eachcol(pokes)]...)
end

function photon_counter(seed)
    # One monochromatic or spectrally resolved image per exposure. Each
    # normalized unit corresponds to 10¹⁰ expected electrons at the clear peak.
    seconds, qe, peak_rate = 0.5, 0.8, 2.5e10
    detector = Detector(exposure_duration=seconds, qe=qe,
        noise=NoisePhotonReadout(2.0), sensor=CCDSensor())
    rng = Xoshiro(seed)
    return function (power)
        frame = capture!(detector, peak_rate .* power, rng)
        return frame ./ (seconds * qe * peak_rate)
    end
end

function acquire(relays, command, G; detect=identity)
    plus = [0.30 0.0 0.0; 0.0 0.0 -0.30; 0.0 -0.25 0.0; 0.0 0.0 0.30]
    # The first mirror alone needs both sine and cosine probes. Its two
    # quadratures are observable even though the two speckles are coupled.
    if size(G,2) == 2
        plus = [0.30 0.0; 0.0 0.30]
    end
    current = copy(command)
    function expose!(out)
        for (j,p) in enumerate(relays)
            # Constant incoherent background, calibrated normalized powers.
            image = focal_field(p,current)
            out[2j-1:2j] .= detect(abs2.(image) .+ 0.0002)[control_pixels]
        end
    end
    active = command[1:size(G,2)]
    function apply!(q)
        return copyto!(view(current,1:length(q)),q)
    end
    data = Calibration.pairwise_observations(expose!, apply!, active, plus, -0.86plus;
        samples=size(G,1))
    @assert current == command && data.restored_command == active
    probe = prepare(PairwiseProbing(), ProbeSpecification(size(G,1), size(plus,2)))
    fit = process(probe, PairwiseProbeInputs(data.positive_intensity, data.negative_intensity,
        G*(data.positive_command .- data.baseline), G*(data.negative_command .- data.baseline)))
    all(==(2), fit.rank) || error("unobservable sample")
    return fit.field, data
end

function close_loop(relays; probes, model=relays, mirrors=2, limit=Inf, detect=identity)
    mirrors in (1,2) || throw(ArgumentError("choose one or two mirrors"))
    G = vcat(response.(model)...)[:,1:2mirrors]
    weights = repeat(fill(1/length(relays),length(relays)); inner=2)
    design = [real(G); imag(G)] .* sqrt.([weights;weights])
    β = (0.01 * opnorm(design))^2
    box = isfinite(limit) ? (; lower=fill(-limit,2mirrors), upper=fill(limit,2mirrors)) : (;)
    plan = prepare(ElectricFieldConjugation(; regularization=β),
        EFCSpecification(G, weights; box...))
    commands = zeros(4,5)
    fields = zeros(ComplexF64, size(G,1), 5)
    throughput = zeros(5)
    candidate_saturation = 0
    for i in 1:5
        command = commands[:,i]
        fields[:,i] .= vcat([focal_field(p,command)[control_pixels] for p in relays]...)
        throughput[i] = mean(abs2(focal_field(p,command; companion=true)[10,7]) for p in relays)
        i == 5 && break
        # Only the truth-field reference uses the propagated complex field.
        E = probes ? first(acquire(relays,command,G; detect)) : fields[:,i]
        active = command[1:2mirrors]
        fit = process(plan, EFCInputs(E; applied_command=active))
        fit.converged || error("EFC failed to converge")
        candidate_saturation += count(fit.saturated)
        commands[1:2mirrors,i+1] .= active .+ 0.85 .* fit.increment
    end
    p = first(relays)
    strokes = [commands[j,end]*p.c + commands[j+1,end]*p.s for j in (1,3)]
    rms_nm = sqrt(mean(s -> mean(abs2,s), strokes))
    peak_nm = maximum(s -> maximum(abs,s), strokes)
    contrast = vec(mean(abs2,fields; dims=1))
    saturation = count(q -> abs(q) >= limit, commands[:,2:end])
    return (; fields, contrast, commands, throughput, rms_nm, peak_nm, saturation,
        candidate_saturation)
end

function qualify_dark_hole()
    source = joinpath(pkgdir(AdaptiveOpticsCalibration), "test", "reference_high_contrast", "hcipy.toml")
    ref = TOML.parsefile(source)["wavefront_control"]
    table(k) = permutedims(reduce(hcat, ref[k]))
    complex_table(k) = complex.(table(k*"_real"),table(k*"_imag"))
    p = make_relay(λ₀)
    G = response(p)
    @test G ≈ push_pull(p,ref["push_pull_step_nm"]) rtol=2e-9
    @test G ≈ complex_table("field_response") rtol=2e-9
    fit, data = acquire((p,), zeros(4), complex_table("field_response"))
    @test data.positive_intensity ≈ table("measured_plus") atol=2e-12
    @test data.negative_intensity ≈ table("measured_minus") atol=2e-12
    @test fit ≈ complex.(ref["pairwise_fit_real"],ref["pairwise_fit_imag"]) atol=2e-12
    truth = close_loop((p,); probes=false)
    @test truth.commands ≈ table("commands_nm")' atol=1e-7
    @test truth.contrast ≈ ref["mean_contrast"] atol=2e-11
    @test truth.throughput ≈ ref["companion_peak_throughput"] atol=2e-10
    for (command, expected) in zip(eachrow(table("commands_nm")), eachrow(complex_table("nonlinear_fields")))
        @test focal_field(p,command)[control_pixels] ≈ expected atol=2e-12
    end
    single = close_loop((p,); probes=false, mirrors=1)
    mismatch = close_loop((p,); probes=false, model=(make_relay(λ₀; z=1.15separation),))
    @test single.contrast ≈ ref["one_dm_contrast"] atol=2e-11
    @test mismatch.contrast ≈ ref["mismatch_contrast"] atol=2e-11
    estimated = close_loop((p,); probes=true, limit=2.0)
    probed_single = close_loop((p,); probes=true, mirrors=1, limit=2.0)
    @test all(iszero,probed_single.commands[3:4,:])
    @test last(probed_single.contrast) < first(probed_single.contrast)
    @test estimated.candidate_saturation == estimated.saturation == 0
    @test last(estimated.contrast) < first(estimated.contrast)/1e4
    @test last(estimated.contrast) < last(single.contrast)
    @test close_loop((p,); probes=true, limit=2.0) == estimated
    # Shot and read noise must change the commands without erasing the
    # correction. Repeat from the same detector RNG and mirror settings.
    noisy_loop() = close_loop((p,); probes=true, limit=2.0, detect=photon_counter(42))
    noisy = noisy_loop()
    @test last(noisy.contrast) < first(noisy.contrast)/100
    @test noisy.commands != estimated.commands
    @test noisy_loop() == noisy
    broad = close_loop(make_relay.((620e-9,λ₀,680e-9)); probes=true, limit=2.0)
    @test last(broad.contrast) < first(broad.contrast)/10
    fixed = close_loop(map(λ -> make_relay(λ; sampling_wavelength=λ₀),
        (620e-9,λ₀,680e-9)); probes=true, limit=2.0)
    @test last(fixed.contrast) < first(fixed.contrast)/10
    for (name,r) in pairs((; truth, single, probed_single, mismatch, estimated, noisy, broad, fixed))
        println((; name, initial=first(r.contrast), final=last(r.contrast),
            throughput=last(r.throughput), r.rms_nm, r.peak_nm, r.saturation, r.candidate_saturation, iterations=4))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    @testset "Two-mirror nonlinear correction" begin
        qualify_dark_hole()
    end
end
