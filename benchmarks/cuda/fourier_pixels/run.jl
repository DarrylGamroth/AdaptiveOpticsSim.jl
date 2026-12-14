using AdaptiveOpticsSim, CUDA, FFTW, LinearAlgebra, MathDx, Statistics
using AdaptiveOpticsSim.AlgorithmGraphs
using cuTile: cuTile
import cuTile as ct

const B = AdaptiveOpticsSim.Backends
const SH = AdaptiveOpticsSim.WavefrontSensors
const C = CUDA.CUDACore

include("cutile.jl")
include("mathdx.jl")
include("timing.jl")

# Use native AOS preparation and output layouts, including the masked lenslets.
function sensor(opd, amplitude, config)
    (; side, sub, padding, pixels, pitch, diameter) = config
    node = shack_hartmann_rate_node(:sensor; resolution=side * sub,
        telescope_diameter_m=diameter, n_lenslets=side, n_pix_subap=pixels,
        diffraction_padding=padding, pixel_scale_arcsec=pitch,
        detector_sampling=:fourier, valid_subaperture_threshold=0.6,
        source_wavelength_m=800e-9, source_photon_irradiance_m2_s=1,
        opd_schema="test.opd/1", amplitude_schema="test.amplitude/1",
        photon_rate_schema="test.rate/1", T=eltype(opd))
    definition = algorithm_graph((node,);
        inputs=(graph_input(:opd, :sensor => :opd, opd),
            graph_input(:amplitude, :sensor => :amplitude, amplitude)),
        outputs=(graph_output(:rate, :sensor => :photon_rate),))
    graph = prepare_algorithm_graph(definition; target=B.compute_device(opd),
        execution=StreamGraphExecution())
    p = AlgorithmGraphs.prepared_graph_node(graph, Val(:sensor)).prepared
    @assert size(p.workspace.fft_stack) == (sub * padding, sub * padding, side^2)
    @assert size(p.workspace.sampled_spot_cube) == (side^2, pixels, pixels)
    return (; graph, p)
end

function detector_arguments(p)
    w = p.workspace
    image = p.output.values
    scale = SH.sh_fft_amplitude_scale(eltype(image), size(w.fft_stack, 1))
    return (w.sampled_spot_cube, image, w.fft_stack, p.plan.pixel_integration.weights,
        p.optics.front_end.layout.valid_mask, scale)
end

function detectors(p)
    style = B.execution_style(p.input.opd)
    image = p.output.values
    integration = p.plan.pixel_integration
    args = detector_arguments(p)
    aos() = SH._enqueue_sh_detector!(style, image, p.optics, integration)
    tile = tile_detector(args...)
    if eltype(image) === Float32
        return (; aos, tile, dx=dx_detector(args...))
    end
    return (; aos, tile)
end

function pack_pupil(p)
    style = B.execution_style(p.input.opd)
    source = p.optics.front_end.source
    wavelength = SH._sh_front_end_wavelength(p.optics, p.input)
    return () -> SH._enqueue_sh_pupil_stack!(style, p.optics, p.input, source, wavelength)
end

function with_fft(p, detector)
    pupil! = pack_pupil(p)
    w = p.workspace
    return function ()
        pupil!()
        B.enqueue_fft_plan!(w.fft_stack, w.fft_stack_plan)
        detector()
    end
end

function frames(p, integrations)
    # Capture the actual AOS entry point as the baseline.
    aos() = SH.enqueue_wfs_optical_products!(p.output, p.input, p)
    paths = merge(map(detector -> with_fft(p, detector), integrations), (; aos))
    n = size(p.workspace.fft_stack, 1)
    if eltype(p.input.opd) === Float32 && n == 16
        pupil! = pack_pupil(p)
        fused = dx_fused(detector_arguments(p)...)
        return merge(paths, (; fused=() -> (pupil!(); fused())))
    end
    return paths
end

function capture(f)
    f()
    CUDA.synchronize()
    graph = C.capture(f)
    nodes = C.nodes(graph)
    @assert !isempty(nodes) && all(n -> C.nodetype(n) == C.CU_GRAPH_NODE_TYPE_KERNEL, nodes)
    executable = C.instantiate(graph)
    replay() = C.launch(executable)
    replay()
    CUDA.synchronize()
    # Retain the closure and its buffers for the lifetime of the executable.
    return (; f, replay, kernels=length(nodes))
end

relative_error(x, y) = norm(x - y) / norm(y)

function verify!(runner, p, ref, complete, faint)
    w = p.workspace
    # All competitors borrow the same AOS destinations.
    complete && fill!(w.fft_stack, NaN)
    fill!(w.sampled_spot_cube, NaN)
    fill!(p.output.values, NaN)
    runner.replay()
    CUDA.synchronize()
    field = Array(w.fft_stack)
    spots = Array(w.sampled_spot_cube)
    image = Array(p.output.values)
    expected = ref.output.values
    cube = ref.workspace.sampled_spot_cube
    mask = vec(ref.optics.front_end.layout.valid_mask_host)
    @assert all(iszero, spots[.!mask, :, :])
    @assert all(>=(0), image) && all(>=(0), spots)
    @assert 0 < maximum(cube[faint, :, :]) < 1e-7 * maximum(cube)
    errors = (field=relative_error(field, ref.workspace.fft_stack),
        spots=relative_error(spots, cube), image=relative_error(image, expected),
        flux=abs(sum(Float64, image) / sum(expected) - 1),
        faint=relative_error(spots[faint, :, :], cube[faint, :, :]))
    @assert maximum(errors) < (eltype(image) === Float32 ? 5e-6 : 2e-12) errors
    return errors
end

function check_mask!(runners, p)
    # Pupil packing usually zeros invalid lenslets. Supply nonzero data there
    # so a missing detector mask cannot pass on the strength of that earlier step.
    valid = p.optics.front_end.layout.valid_mask_host
    @assert any(valid) && !all(valid)
    fill!(p.workspace.fft_stack, 1)
    m = size(p.workspace.sampled_spot_cube, 2)
    for runner in runners
        fill!(p.workspace.sampled_spot_cube, NaN)
        fill!(p.output.values, NaN)
        runner.replay()
        CUDA.synchronize()
        cube = Array(p.workspace.sampled_spot_cube)
        image = Array(p.output.values)
        @assert all(iszero, cube[.!vec(valid), :, :])
        @assert all(iszero, image[.!repeat(valid; inner=(m, m))])
        @assert all(>(0), cube[vec(valid), :, :])
    end
end

function workload(T, config; timing=true)
    (; side, sub) = config
    n = side * sub
    opd = T[5e-8sin(0.3i + 0.13j) + 3e-8cos(0.5j - 0.03i) for i in 1:n, j in 1:n]
    amplitude = T[0.8 + 0.1sin(0.7i + 0.03j) for i in 1:n, j in 1:n]
    # Attenuate one central lenslet by 10⁻⁸ in intensity.
    center = cld(side, 2)
    faint = center + (center - 1) * side
    patch = (center - 1) * sub .+ (1:sub)
    amplitude[patch, patch] .*= T(1e-4)
    cpu = sensor(Float64.(opd), Float64.(amplitude), config)
    gpu = sensor(CuArray(opd), CuArray(amplitude), config)
    p = gpu.p
    @assert Array(p.optics.front_end.layout.valid_mask) == cpu.p.optics.front_end.layout.valid_mask_host
    println(T, " ", config, " ratio=", p.workspace.sampling_ratio)
    flush(stdout)
    integrations = detectors(p)
    paths = frames(p, integrations)
    paths.aos()
    detectors_captured = map(capture, integrations)
    frames_captured = map(capture, paths)
    check_mask!(detectors_captured, p)
    for changed in (false, true)
        if changed
            opd .*= -2
            amplitude .*= T(0.75)
            for plan in (cpu.p, p)
                copyto!(plan.input.opd, convert.(eltype(plan.input.opd), opd))
                copyto!(plan.input.amplitude, convert.(eltype(plan.input.amplitude), amplitude))
            end
        end
        step_graph!(cpu.graph)
        # Refill the in-place FFT once for the detector-only measurements.
        frames_captured.aos.replay()
        for (scope, runners) in ((:pixels, detectors_captured), (:frame, frames_captured))
            for (name, runner) in pairs(runners)
                errors = verify!(runner, p, cpu.p, scope === :frame, faint)
                println("check ", scope, " ", name, " changed=", changed, " ", errors)
            end
        end
        flush(stdout)
    end
    if timing
        frames_captured.aos.replay()
        compare(:pixels, detectors_captured)
        compare(:frame, frames_captured)
    end
    return nothing
end

function main(args)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    FFTW.set_num_threads(1)
    @show VERSION pkgversion(AdaptiveOpticsSim) pkgversion(CUDA) pkgversion(MathDx) pkgversion(ct)
    @show CUDA.runtime_version() CUDA.name(CUDA.device()) CUDA.capability(CUDA.device())
    small = (; side=16, sub=8, padding=2, pixels=8,
        pitch=1.5 * SH.sh_pixel_scale_init(0.25, 2, 8e-7), diameter=4.0)
    large = (; side=16, sub=30, padding=4, pixels=22, pitch=0.697, diameter=1.22)
    for side in (8, 16, 32)
        workload(Float32, merge(small, (; side, diameter=side / 4));
            timing=!("--verify" in args))
    end
    for (T, config) in ((Float32, large), (Float64, small), (Float64, large))
        workload(T, config; timing=!("--verify" in args))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
