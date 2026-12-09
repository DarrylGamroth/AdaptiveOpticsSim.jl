# Run with <cuda|amdgpu> <trace|allocations>. The shared benchmark driver
# supplies the public step, native profiler ranges and allocation counters.
include("measure.jl")
import Proper

function corrected_branch(target, scale)
    correction = (op="add_opd", name="correction", input="correction", size=(17,17),
        axes=(1,2), sampling_m=(0.00025,0.00025), center_pixel=(9.0,9.0),
        schema="test.correction/1", outside_opd_m=0.0)
    steps = (correction, (op="lens", focal_length_m=0.12),
        (op="propagate", distance_m=0.12), (op="multiply", amplitude=scale))
    config = (; resolution=32, pupil_resolution=16, diameter_m=0.008, wavelength_um=1.55, steps)
    node = proper_optical_train_node_factory(; T=Float32)(:optics, config, (;))
    plane(n) = fill!(Backends.allocate_device_array(target, Float32, n, n), 0)
    inputs = (graph_input(:pupil_opd, :optics => :pupil_opd, plane(16)),
        graph_input(:pupil_amplitude, :optics => :pupil_amplitude, plane(16)),
        graph_input(:screen, :optics => :correction, plane(17)))
    definition = algorithm_graph((node,); inputs, outputs=(graph_output(:intensity, :optics => :output),))
    return prepare_algorithm_graph(definition; target, execution=CapturedGraphExecution())
end

function measure_prefix()
    @assert MODE in ("trace", "allocations") && Threads.nthreads() == 1 && Accelerator.functional()
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    target = Backends.compute_device(DeviceArray(zeros(Float32, 1)))
    graphs = (first=corrected_branch(target, 1.0), second=corrected_branch(target, 0.5))
    owner = prepare_external_pupil(graphs; exposure_durations=map(_ -> ModelDuration(4), graphs),
        observations=map(_ -> (output=:intensity, sampling_node=:optics), graphs))
    @assert owner.propagation !== nothing
    screen = graph_input(graphs.second, :screen)
    correction = Float32[2e-7sin(i/3 - j/7) for i=1:17, j=1:17]
    flat = zero(correction)
    opd, amplitude = zeros(Float32,16,16), ones(Float32,16,16)
    sink = Returns(nothing)
    sequence = 0
    for (shared, values) in ((true,flat), (false,correction))
        copyto!(screen, values)
        step_allocations(sink, owner, opd, amplitude, sequence + 1, WARMUP ÷ 2)
        sequence += WARMUP
        @assert owner.propagation.state.shared == shared
        if MODE == "allocations"
            stats = step_allocations(sink, owner, opd, amplitude, sequence + 1, SAMPLES ÷ 2)
            sequence += SAMPLES
            @assert owner.propagation.state.shared == shared
            println((; shared, steps=SAMPLES, stats...))
        end
    end
    if MODE == "trace"
        capture() do
            for (shared, values) in ((true,flat), (false,correction))
                copyto!(screen, values)
                for _ in 1:TRACE_SAMPLES
                    sequence += 1
                    mark(shared ? "matched" : "fallback") do
                        step!(sink, owner, opd, amplitude, sequence)
                    end
                    @assert owner.propagation.state.shared == shared
                end
            end
        end
    end
end

measure_prefix()
