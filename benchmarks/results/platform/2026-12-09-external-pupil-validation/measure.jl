using AdaptiveOpticsSim, AdaptiveOpticsSim.AlgorithmGraphs
using LinearAlgebra, SHA, Test, TOML
import AdaptiveOpticsSim.Backends

const BACKEND, MODE = ARGS[1:2]
const BASELINE = "fffab9086b581fcfb83c4adba4e8118426c92c44"
const DOMAIN = ntuple(_ -> UInt8(1), 16)
const WARMUP = 64
const SAMPLES = 2_000
const TRACE_SAMPLES = 4
const SCENARIO = get(ARGS, MODE == "trace" ? 3 : 4, "")
const SHARED = SCENARIO in ("shared", "shared-detector")

if BACKEND == "cuda"
    import CUDA
    const Accelerator = CUDA
    const DeviceArray = CUDA.CuArray
    const AllocStats = CUDA.CUDACore.alloc_stats
    const NVTX = CUDA.CUDATools.Profile.NVTX
    CUDA.allowscalar(false)
    @eval mark(f, name) = NVTX.@range name f()
    @eval capture(f) = CUDA.@profile external=true f()
elseif BACKEND == "amdgpu"
    import AMDGPU
    const Accelerator = AMDGPU
    const DeviceArray = AMDGPU.ROCArray
    const AllocStats = AMDGPU.alloc_stats
    AMDGPU.allowscalar(false)

    function mark(f, name)
        ccall((:roctxRangePushA, "librocprofiler-sdk-roctx.so"), Cint, (Cstring,), name)
        try
            return f()
        finally
            ccall((:roctxRangePop, "librocprofiler-sdk-roctx.so"), Cint, ())
        end
    end

    function capture(f)
        @assert ccall((:roctxProfilerResume, "librocprofiler-sdk-roctx.so"),
            Cint, (UInt64,), 0) == 0
        try
            return f()
        finally
            @assert ccall((:roctxProfilerPause, "librocprofiler-sdk-roctx.so"),
                Cint, (UInt64,), 0) == 0
        end
    end
else
    error("expected cuda or amdgpu")
end

include(joinpath(@__DIR__, "../../../../test/external_exposure_execution_fixture.jl"))

if SHARED
    import Proper
end

function shared_optical_graph(target, opd, amplitude, scale)
    prefix = ((op="lens", focal_length_m=0.1), (op="propagate", distance_m=0.02))
    branch = (op="multiply", amplitude=scale)
    finish = (op="propagate", distance_m=0.03)
    config = (; resolution=4, pupil_resolution=4, diameter_m=0.004, wavelength_um=1.55,
        steps=(prefix..., branch, finish))
    node = proper_optical_train_node_factory(; T=Float32)(:optics, config, (;))
    return prepare_algorithm_graph(algorithm_graph((node,);
        inputs=(graph_input(:pupil_opd, :optics => :pupil_opd, opd),
            graph_input(:pupil_amplitude, :optics => :pupil_amplitude, amplitude)),
        outputs=(graph_output(:intensity, :optics => :output),));
        target, execution=CapturedGraphExecution())
end

function shared_owner(target)
    opd = Backends.allocate_device_array(target, Float32, 4, 4)
    amplitude = similar(opd)
    fill!(opd, 0)
    fill!(amplitude, 1)
    first = shared_optical_graph(target, opd, amplitude, 1.0)
    second = shared_optical_graph(target, opd, amplitude, 0.5)
    observation = (output=:intensity, sampling_node=:optics)
    first_observation = if SCENARIO == "shared-detector"
        step_graph!(first)
        pitch = optical_sampling_m(AlgorithmGraphs.prepared_graph_node(first, :optics))
        reset_graph!(first)
        merge(observation, (; response=exposure_detector_response(target, (pitch, pitch))))
    else
        observation
    end
    owner = prepare_external_pupil((; first, second);
        exposure_durations=(first=ModelDuration(4), second=ModelDuration(4)),
        observations=(first=first_observation, second=observation))
    @assert owner.propagation !== nothing
    return owner
end

struct CountFrames
    first::Base.RefValue{Int}
    fringed::Base.RefValue{Int}
    unfringed::Base.RefValue{Int}
end

struct CountSharedFrames
    first::Base.RefValue{Int}
    second::Base.RefValue{Int}
end

function (sink::CountSharedFrames)(name, image, metadata)
    if name === :first
        SCENARIO == "shared-detector" && @assert metadata.quantity === :detector_frame
        sink.first[] += 1
    else
        @assert name === :second && sink.first[] == sink.second[] + 1
        sink.second[] += 1
    end
    return nothing
end

function (sink::CountFrames)(name, image, metadata)
    if name === :first
        @assert metadata.quantity === :detector_frame
        sink.first[] += 1
    else
        @assert sink.first[] == sink.fringed[] + sink.unfringed[] + 1
        if metadata.chopped_image_kind === :fringed
            sink.fringed[] += 1
        else
            @assert metadata.chopped_image_kind === :unfringed
            sink.unfringed[] += 1
        end
    end
    return nothing
end

function step!(sink, owner, opd, amplitude, sequence)
    @assert step_external_pupil!(sink, owner, opd, amplitude,
        ModelTimestamp(2 * (sequence - 1)), ModelDuration(2);
        domain=DOMAIN, generation=UInt64(1), sequence=UInt64(sequence))
    return nothing
end

validate!(execution, intensity, response) =
    AlgorithmGraphs._validate_external_intensity!(execution, intensity, response)

device_allocations() = (AllocStats.alloc_count, AllocStats.alloc_bytes)

function allocations(f, count)
    allocations_before, bytes_before = device_allocations()
    host_bytes = @allocated f(count)
    allocations_after, bytes_after = device_allocations()
    return (host_bytes=host_bytes, device_allocations=allocations_after - allocations_before,
        device_bytes=bytes_after - bytes_before)
end

function step_allocations(sink, owner, opd, amplitude, start, count)
    counts_before, bytes_before = device_allocations()
    no_emission = emission = 0
    for sequence in start:(start + 2 * count - 1)
        host_bytes = @allocated step!(sink, owner, opd, amplitude, sequence)
        if isodd(sequence)
            no_emission += host_bytes
        else
            emission += host_bytes
        end
    end
    counts_after, bytes_after = device_allocations()
    return (no_emission_host_bytes=no_emission, emission_host_bytes=emission,
        device_allocations=counts_after - counts_before, device_bytes=bytes_after - bytes_before)
end

function trace!(sink, owner, opd, amplitude, execution, intensity, response)
    traced_emit = (name, image, metadata) -> mark(name === :first ? "emit-first" : "emit-second") do
        sink(name, image, metadata)
    end
    # Warm the callback specialization before capture. Its marker regions
    # identify the validation performed after returning from the first callback.
    for sequence in 1:WARMUP
        step!(traced_emit, owner, opd, amplitude, sequence)
    end
    validate!(execution, intensity, response)
    capture() do
        for repetition in 1:TRACE_SAMPLES
            mark(() -> validate!(execution, intensity, response), "validate")
            sequence = WARMUP + 2 * repetition - 1
            mark(() -> step!(traced_emit, owner, opd, amplitude, sequence), "no-emission")
            mark(() -> step!(traced_emit, owner, opd, amplitude, sequence + 1), "emission")
        end
    end
    return nothing
end

function main()
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    @assert Threads.nthreads() == 1 && Accelerator.functional()
    target = Backends.compute_device(DeviceArray(zeros(Float32, 1)))
    if SHARED
        owner = shared_owner(target)
        sink = CountSharedFrames(Ref(0), Ref(0))
    else
        owner, _ = exposure_execution_owner(target)
        sink = CountFrames(Ref(0), Ref(0), Ref(0))
    end
    if SCENARIO == "single"
        owner = prepare_external_pupil((first=owner.graphs.first,);
            exposure_durations=(first=ModelDuration(4),),
            observations=(first=owner.observations.first,))
    end
    opd = zeros(Float32, 4, 4)
    amplitude = ones(Float32, 4, 4)
    execution = first(owner.exposure_execution.first)
    intensity = graph_output(owner.graphs.first, :intensity)
    response = AlgorithmGraphs._observation_response(owner.observations.first)

    if MODE == "trace"
        trace!(sink, owner, opd, amplitude, execution, intensity, response)
    elseif MODE == "allocations"
        Accelerator.versioninfo()
        valid = n -> foreach(_ -> validate!(execution, intensity, response), 1:n)
        step_allocations(sink, owner, opd, amplitude, 1, WARMUP ÷ 2)
        allocations(valid, WARMUP)
        validation = allocations(valid, SAMPLES)
        steps = step_allocations(sink, owner, opd, amplitude, WARMUP + 1, SAMPLES)
        root = pkgdir(AdaptiveOpticsSim)
        patch = read(`git -C $root diff --no-ext-diff --binary $BASELINE -- src ext`)
        open(ARGS[3], "w") do io
            TOML.print(io, Dict("backend" => BACKEND, "backend_version" => string(pkgversion(Accelerator)),
                "julia" => string(VERSION), "julia_threads" => Threads.nthreads(),
                "ka_version" => string(pkgversion(AdaptiveOpticsSim.KernelAbstractions)),
                "aos_commit" => readchomp(`git -C $root rev-parse HEAD`),
                "source_patch_sha256" => bytes2hex(sha256(patch)), "samples_per_phase" => SAMPLES,
                "validation" => Dict(pairs(validation)), "steps" => Dict(pairs(steps))))
        end
    else
        error("expected trace or allocations")
    end
    if SHARED
        @assert sink.first[] == sink.second[] > 0
        @assert owner.propagation.state.shared
        first_intensity = Array(graph_output(owner.graphs.first, :intensity))
        second_intensity = Array(graph_output(owner.graphs.second, :intensity))
        @assert sum(first_intensity) > 0
        @assert isapprox(second_intensity, 0.25f0 .* first_intensity; rtol=8e-4, atol=8e-6)
        if response !== nothing
            # 4 ns × 10⁹ photons/s × 0.5 QE = 2 electrons per unit intensity.
            frame = Array(graph_output(response.graph, response.output))
            @assert isapprox(frame, 2 .* first_intensity; rtol=2e-6)
        end
    elseif SCENARIO == "single"
        @assert sink.first[] > 0 && sink.fringed[] == sink.unfringed[] == 0
    else
        @assert sink.first[] == sink.fringed[] + sink.unfringed[]
        @assert sink.fringed[] == sink.unfringed[] > 0
    end
    if !SHARED && response !== nothing
        @assert all(==(4f0), Array(graph_output(response.graph, response.output)))
    end
    return nothing
end

main()
