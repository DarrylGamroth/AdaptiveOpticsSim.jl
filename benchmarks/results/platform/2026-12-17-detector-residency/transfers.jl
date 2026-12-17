# Run once unprofiled, then with the same arguments followed by "trace".
const BACKEND = first(ARGS)
include("../../../gpu_profile_ranges.jl")
using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using AdaptiveOpticsSim.Detectors
using Random

function detector_graph(input, target)
    sensor = cmos_acquisition_node(:detector;
        rows=size(input, 1), columns=size(input, 2), pixel_scale_arcsec=0.1,
        wavelength_m=750e-9, exposure_duration_s=1, quantum_efficiency=1,
        bits=12, full_well_e=4095, photon_noise=true, readout_noise=true,
        readout_noise_e=1.0, rng_seed=0x1811, photon_rate_schema="rate.f32/1",
        frame_schema="frame.f32/1")
    definition = algorithm_graph((sensor,); name=:detector_residency,
        inputs=(graph_input(:rate, :detector => :photon_rate, input),),
        outputs=(graph_output(:frame, :detector => :frame),))
    return prepare_algorithm_graph(definition; target, execution=CapturedGraphExecution())
end

function run_stage(f, label)
    mark(label) do
        f()
        Accelerator.synchronize()
    end
end

function main()
    rate = DeviceArray(fill(64f0, 64, 64))
    target = Backends.compute_device(rate)
    graph = detector_graph(rate, target)
    @assert captured_graph_node_count(graph) == 1
    det = Detector(; noise=NoiseNone(), bits=12, full_well=4095, output_type=UInt16,
        exposure_duration=1, qe=1, sensor=CMOSSensor(; T=Float32),
        response_model=NullFrameResponse(), T=Float32,
        backend=Backends.compute_device_backend(target))
    capture!(det, rate)
    host_rng = MersenneTwister(23)
    counter = Backends._prepare_counter_rng(target, UInt64(23))
    samples = copy(rate)
    correction = ReferenceRowCommonModeCorrection(1)
    function stages()
        run_stage("counter") do
            Detectors.poisson_noise_frame!(det, counter, samples)
            Detectors.randn_frame_noise!(det, counter, samples)
        end
        copyto!(samples, rate)
        run_stage("caller_rng") do
            Detectors.poisson_noise_frame!(det, host_rng, samples)
            Detectors.randn_frame_noise!(det, host_rng, samples)
        end
        run_stage("correction") do
            Detectors.apply_readout_correction!(correction, samples, det)
        end
        run_stage("adc") do
            Detectors.apply_saturation!(det)
            Detectors.apply_quantization!(det)
            Detectors.write_output!(det)
        end
        run_stage("captured") do
            step_graph!(graph)
        end
    end
    step_graph!(graph)
    first_frame = Array(graph_output(graph, Val(:frame)))
    @assert all(isfinite, first_frame) && sum(first_frame) > 0
    stages()
    copyto!(samples, rate)
    Accelerator.synchronize()
    if last(ARGS) == "trace"
        capture(stages)
    else
        stages()
    end
    @assert only(Array(counter.state.draw_sequence)) == 4
    reset_graph!(graph)
    step_graph!(graph)
    @assert Array(graph_output(graph, Val(:frame))) == first_frame
    println(BACKEND, " reset matched")
end

main()
