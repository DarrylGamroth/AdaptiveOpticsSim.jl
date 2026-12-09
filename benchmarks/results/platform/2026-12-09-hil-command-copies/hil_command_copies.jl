using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.Backends
using LinearAlgebra, SHA, TOML

const BACKEND, MODE = ARGS[1:2]
const PORTS = (:dm, :tiptilt, :offload)
const MODES = (128, 2, 13)
const ROWS, COLUMNS = 16, 12
const REPLAYS = 12_000
const WARMUP = 64
const TRACE_CYCLES = 4
const BASELINE_COMMIT = "8632fc9d0c2588c5f30a851605ba141b3735a3df"

if BACKEND == "cuda"
    import CUDA
    const Accelerator = CUDA
    const DeviceArray = CUDA.CuArray
    const NVTX = CUDA.CUDATools.Profile.NVTX
    const AllocStats = CUDA.CUDACore.alloc_stats
    CUDA.allowscalar(false)
    @eval mark(f, name) = NVTX.@range name f()
    @eval capture(f) = CUDA.@profile external=true f()
    function with_pinned_commands(f)
        buffers = NamedTuple{PORTS}(map(n -> CUDA.pin(zeros(Float32, n)), MODES))
        return f(buffers)
    end
elseif BACKEND == "amdgpu"
    import AMDGPU
    const Accelerator = AMDGPU
    const DeviceArray = AMDGPU.ROCArray
    const AllocStats = AMDGPU.alloc_stats
    AMDGPU.allowscalar(false)

    function expire_pool_stats!()
        # Exercise the dependency's ten-second refresh branch between two
        # otherwise warmed operations, without changing its pressure settings.
        stats = AMDGPU.memory_stats()
        Base.@atomic stats.last_updated = 0.0
        return nothing
    end
    function with_pinned_commands(f)
        hip, mem = AMDGPU.HIP, AMDGPU.Mem
        owners = map(n -> mem.HostBuffer(n * sizeof(Float32), hip.hipHostAllocDefault), MODES)
        try
            buffers = NamedTuple{PORTS}(map(owners, MODES) do owner, n
                unsafe_wrap(Array, convert(Ptr{Float32}, owner), (n,))
            end)
            return f(buffers)
        finally
            foreach(mem.free, owners)
        end
    end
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

initial_values(port) = Float32.(mod.(1:MODES[port], 5) .- port)
mode_basis(port, row, column, mode) = Float32(mod(row + 2column + mode, 7) - port)

function make_graph()
    nodes = ntuple(length(PORTS)) do port
        modal_opd_expansion_node(PORTS[port]; pupil_rows=ROWS, pupil_columns=COLUMNS,
            mode_count=MODES[port], coefficients_schema="bench.hil.command/1",
            opd_schema="bench.hil.opd/1", basis_schema="bench.hil.basis/1",
            pupil_support_schema="bench.hil.support/1")
    end
    commands = ntuple(DeviceArray ∘ initial_values, length(PORTS))
    inputs = ntuple(port -> graph_input(PORTS[port], PORTS[port] => :coefficients,
        commands[port]), length(PORTS))
    outputs = (graph_output(:frame, :dm => :opd),
        graph_output(:tiptilt_opd, :tiptilt => :opd),
        graph_output(:offload_opd, :offload => :opd))
    parameters = ntuple(length(PORTS)) do port
        basis = DeviceArray([mode_basis(port, row, column, mode)
            for row in 1:ROWS, column in 1:COLUMNS, mode in 1:MODES[port]])
        support = DeviceArray(trues(ROWS, COLUMNS))
        return (sparse_parameter(PORTS[port] => :basis, basis),
            sparse_parameter(PORTS[port] => :pupil_support, support))
    end
    definition = algorithm_graph(nodes; inputs, outputs, parameters=Tuple(Iterators.flatten(parameters)))
    return prepare_algorithm_graph(definition; target=compute_device(first(commands)),
        execution=CapturedGraphExecution())
end

prepare_boundary(graph) = prepare_graph_hil_boundary(graph; command_input=PORTS, frame_output=:frame)

function write_response!(boundary, sequence)
    for (port, buffer) in enumerate(values(hil_command_buffer(boundary)))
        fill!(buffer, Float32(mod(sequence, 7)) + port)
    end
    return nothing
end

function stage_response!(boundary)
    sequence = step_hil_frame!(boundary)
    write_response!(boundary, sequence)
    return sequence
end

function cycle!(boundary)
    adopt_hil_command!(boundary, stage_response!(boundary))
    return nothing
end

function verify_outputs(boundary, response)
    output_names = (:frame, :tiptilt_opd, :offload_opd)
    return ntuple(length(PORTS)) do port
        command = isnothing(response) ? initial_values(port) :
            fill(Float32(mod(response, 7)) + port, MODES[port])
        expected = [sum(command[mode] * mode_basis(port, row, column, mode)
            for mode in eachindex(command)) for row in 1:ROWS, column in 1:COLUMNS]
        observed = Array(graph_output(boundary.graph, output_names[port]))
        @assert expected == observed
        port == 1 && @assert hil_frame_buffer(boundary) == observed
        return bytes2hex(sha256(reinterpret(UInt8, vec(observed))))
    end
end

function verify!(boundary)
    reset_hil_boundary!(boundary)
    @assert all(iszero, hil_frame_buffer(boundary))
    @assert values(hil_command_buffer(boundary)) == ntuple(initial_values, length(PORTS))
    first_sequence = stage_response!(boundary)
    @assert first_sequence == 1
    sequence_zero = verify_outputs(boundary, nothing)
    adopt_hil_command!(boundary, first_sequence)
    # The host exchange buffers can be overwritten immediately after adoption.
    foreach(buffer -> fill!(buffer, -9f0), values(hil_command_buffer(boundary)))
    @assert step_hil_frame!(boundary) == 2
    post_adoption = verify_outputs(boundary, first_sequence)
    discard_hil_command!(boundary, UInt64(2))
    reset_hil_boundary!(boundary)
    @assert step_hil_frame!(boundary) == 1
    @assert verify_outputs(boundary, nothing) == sequence_zero
    discard_hil_command!(boundary, UInt64(1))
    return (; sequence_zero, post_adoption)
end

function trace_cycles!(boundary, stage_label, adoption_label)
    for _ in 1:TRACE_CYCLES
        sequence = mark(() -> step_hil_frame!(boundary), stage_label)
        write_response!(boundary, sequence)
        mark(() -> adopt_hil_command!(boundary, sequence), adoption_label)
    end
    return nothing
end

function trace!(boundary, fresh_graph, pinned)
    if BACKEND == "amdgpu"
        for (role, graph) in ((:pageable, boundary.graph), (:pinned, pinned.graph),
                (:snapshot, fresh_graph))
            stream = Base.unsafe_convert(AMDGPU.HIP.hipStream_t, graph.context.stream)
            println("HIL_STREAM ", role, " ", string(UInt(stream); base=16))
        end
    end
    capture() do
        trace_cycles!(boundary, "stage-frame", "adopt-commands")
        trace_cycles!(pinned, "stage-frame-pinned", "adopt-commands-pinned")
        mark(() -> reset_hil_boundary!(boundary), "reset-boundary")
        mark(() -> prepare_boundary(fresh_graph), "prepare-snapshot")
    end
    return nothing
end

function cycle_allocations(boundary, count)
    before = (AllocStats.alloc_count, AllocStats.alloc_bytes)
    host_bytes = @allocated for _ in 1:count
        cycle!(boundary)
    end
    return (; host_bytes, device_allocations=AllocStats.alloc_count - before[1],
        device_bytes=AllocStats.alloc_bytes - before[2])
end

function adoption_allocations(boundary, count)
    host_bytes = device_allocations = device_bytes = 0
    for _ in 1:count
        sequence = stage_response!(boundary)
        before = (AllocStats.alloc_count, AllocStats.alloc_bytes)
        host_bytes += @allocated adopt_hil_command!(boundary, sequence)
        device_allocations += AllocStats.alloc_count - before[1]
        device_bytes += AllocStats.alloc_bytes - before[2]
    end
    return (; host_bytes, device_allocations, device_bytes)
end

function pool_refresh_allocations(boundary)
    expire_pool_stats!()
    sequence = stage_response!(boundary)
    expire_pool_stats!()
    adoption = @allocated adopt_hil_command!(boundary, sequence)
    expire_pool_stats!()
    cycle = cycle_allocations(boundary, 1)
    return (; adoption_host_bytes=adoption, cycle_host_bytes=cycle.host_bytes,
        cycle_device_allocations=cycle.device_allocations, cycle_device_bytes=cycle.device_bytes)
end

function print_fields(io, fields)
    for (key, value) in pairs(fields)
        TOML.print(io, Dict(String(key) => value))
    end
end

function main()
    BLAS.set_num_threads(1)
    Backends.set_fft_provider_threads!(1)
    @assert Threads.nthreads() == 1
    @assert Accelerator.functional()
    boundary = prepare_boundary(make_graph())
    fingerprints = verify!(boundary)
    println("output SHA-256 ", fingerprints)
    for _ in 1:WARMUP
        cycle!(boundary)
    end
    if MODE == "trace"
        with_pinned_commands() do buffers
            pinned = prepare_graph_hil_boundary(make_graph(); command_input=PORTS,
                frame_output=:frame, command_buffer=buffers)
            @assert verify!(pinned) == fingerprints
            for _ in 1:WARMUP
                cycle!(pinned)
            end
            trace!(boundary, make_graph(), pinned)
        end
    elseif MODE == "allocations"
        Accelerator.versioninfo()
        cycle_allocations(boundary, WARMUP)
        adoption_allocations(boundary, WARMUP)
        measurements = (adoption=adoption_allocations(boundary, REPLAYS),
            cycle=cycle_allocations(boundary, REPLAYS))
        periodic_probe = BACKEND == "amdgpu" ? pool_refresh_allocations(boundary) : nothing
        @assert verify!(boundary) == fingerprints
        root = pkgdir(AdaptiveOpticsSim)
        sources = ["src/algorithm_graphs/hil_boundary.jl",
            "ext/AdaptiveOpticsSimCUDAExt.jl", "ext/AdaptiveOpticsSimAMDGPUExt.jl"]
        patch = read(`git -C $root diff --no-ext-diff --binary $BASELINE_COMMIT -- $sources`)
        results = (; backend=BACKEND, backend_version=string(pkgversion(Accelerator)),
            julia=string(VERSION), julia_threads=Threads.nthreads(),
            ka_version=string(pkgversion(AdaptiveOpticsSim.KernelAbstractions)),
            aos_commit=readchomp(`git -C $root rev-parse HEAD`),
            transfer_patch_sha256=bytes2hex(sha256(patch)),
            frames=REPLAYS, command_bytes=collect(MODES .* sizeof(Float32)),
            frame_bytes=ROWS * COLUMNS * sizeof(Float32))
        open(ARGS[3], "w") do io
            print_fields(io, results)
            println(io, "\n[fingerprints]")
            print_fields(io, map(collect, fingerprints))
            for (scope, measurement) in pairs(measurements)
                println(io, "\n[measurements.", scope, "]")
                print_fields(io, measurement)
            end
            if periodic_probe !== nothing
                println(io, "\n[amdgpu_periodic_pool_refresh]")
                print_fields(io, periodic_probe)
            end
        end
    else
        error("expected trace or allocations")
    end
    return nothing
end

main()
