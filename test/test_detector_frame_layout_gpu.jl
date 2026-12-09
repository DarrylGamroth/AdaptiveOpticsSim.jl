# Optional selector: julia --project=<gpu-environment> test/test_detector_frame_layout_gpu.jl cuda|amdgpu
using Test
using LinearAlgebra
using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs

length(ARGS) == 1 || error("select cuda or amdgpu")
if only(ARGS) == "cuda"
    using CUDA
    CUDA.allowscalar(false)
    const AdapterGPUArray = CUDA.CuArray
    adapter_gpu_synchronize() = CUDA.synchronize()
    const get_layout_nodes = CUDA.CUDACore.cuGraphGetNodes
elseif only(ARGS) == "amdgpu"
    using AMDGPU
    AMDGPU.allowscalar(false)
    const AdapterGPUArray = AMDGPU.ROCArray
    adapter_gpu_synchronize() = AMDGPU.synchronize()
    const get_layout_nodes = AMDGPU.HIP.hipGraphGetNodes
else
    error("select cuda or amdgpu")
end
BLAS.set_num_threads(1)

function gpu_layout_definition(
    input; range = nothing, rounding = "none", output_element_type = "float32"
)
    config = Dict{String,Any}(
        "input_size" => [2, 3],
        "output_size" => [5, 7],
        "origin" => [1, 2],
        "scale" => 2,
        "bias" => 0.5,
        "rounding" => rounding,
        "output_element_type" => output_element_type,
        "input_schema" => "test.detector-electrons.f32/1",
        "output_schema" => "test.detector-adc.f32/1",
    )
    isnothing(range) || (config["range"] = range)
    document = Dict{String,Any}(
        "schema_version" => 1,
        "name" => "detector_layout",
        "nodes" => [
            Dict(
                "name" => "layout",
                "type" => "detector_frame_layout_f32",
                "config" => config,
            ),
        ],
        "inputs" => [
            Dict(
                "name" => "detector_frame",
                "binding" => "input",
                "destination" => "layout.detector_frame",
            ),
        ],
        "outputs" => [Dict("name" => "frame", "source" => "layout.frame")],
    )
    return load_algorithm_graph(
        document;
        node_types = builtin_graph_node_types(),
        bindings = (; input),
    )
end

function repeat_layout_steps!(graph, n)
    for _ in 1:n
        step_graph!(graph)
    end
    return nothing
end

@testset "Accelerator detector layout stream and capture" begin
    first = reshape(Float32[0, 0.5, 1, -1, 8191.25, 10000], 2, 3)
    second = reverse(first; dims = 2)
    limits = reshape(
        Float32[-Inf, Inf, 32766.5, 32767, prevfloat(1.0f0, 2), nextfloat(1.0f0)], 2, 3
    )
    for options in (
        (;),
        (; range = [0, 16383]),
        (; range = [0, 16383], rounding = "nearest_even"),
        (; range = [0, 16383], rounding = "nearest_even", output_element_type = "uint16"),
        (; range = [1, 65535], rounding = "nearest_even", output_element_type = "uint16"),
    )
        cpu = prepare_algorithm_graph(gpu_layout_definition(copy(first); options...))
        input = AdapterGPUArray(first)
        target = AdaptiveOpticsSim.Backends.compute_device(input)
        definition = gpu_layout_definition(input; options...)
        stream = prepare_algorithm_graph(
            definition; target, execution = StreamGraphExecution()
        )
        captured = prepare_algorithm_graph(
            definition; target, execution = CapturedGraphExecution()
        )
        owner = AlgorithmGraphs.prepared_graph_node(captured, Val(:layout))
        @test typeof(AlgorithmGraphs.graph_node_capture_capability(owner)) ===
            AlgorithmGraphs.GraphNodeCaptureSafe
        @test captured_graph_node_count(captured) == 1
        count = Ref{Csize_t}(0)
        get_layout_nodes(captured.execution.captured.graph, C_NULL, count)
        @test count[] == 1
        @test all(isconcretetype, fieldtypes(typeof(owner)))
        addresses = (pointer(owner.detector_frame), pointer(owner.frame))
        first_result = nothing
        T = get(options, :output_element_type, "float32") == "uint16" ? UInt16 : Float32
        @test eltype(owner.frame) === T
        sources = T === UInt16 ? (first, second, limits) : (first, second, limits, fill(NaN32, size(first)))
        for source in sources
            AlgorithmGraphs.copyto_graph_input!(cpu, :detector_frame, source)
            copyto!(input, source)
            fill!(graph_output(stream, Val(:frame)), 99)
            fill!(graph_output(captured, Val(:frame)), 99)
            adapter_gpu_synchronize() # Publish caller input before retained execution contexts read it.
            step_graph!(cpu)
            step_graph!(stream)
            step_graph!(captured)
            expected = zeros(T, 5, 7)
            values = source .* 2.0f0 .+ 0.5f0
            haskey(options, :range) && (values = clamp.(values, options.range...))
            get(options, :rounding, "none") == "nearest_even" &&
                (values = round.(values, RoundNearest))
            expected[2:3, 3:5] .= values
            actual = Array(graph_output(captured, Val(:frame)))
            @test isequal(actual, expected)
            @test isequal(actual, graph_output(cpu, Val(:frame)))
            @test isequal(actual, Array(graph_output(stream, Val(:frame))))
            isnothing(first_result) && (first_result = actual)
        end
        for graph in (cpu, stream, captured)
            reset_graph!(graph)
            @test graph_step_sequence(graph) == 0
            @test all(iszero, Array(graph_output(graph, Val(:frame))))
        end
        @test (pointer(owner.detector_frame), pointer(owner.frame)) == addresses
        AlgorithmGraphs.copyto_graph_input!(cpu, :detector_frame, first)
        copyto!(input, first)
        adapter_gpu_synchronize()
        for graph in (cpu, stream, captured)
            step_graph!(graph)
            @test Array(graph_output(graph, Val(:frame))) == first_result
        end
        @test (pointer(owner.detector_frame), pointer(owner.frame)) == addresses
        for graph in (stream, captured)
            repeat_layout_steps!(graph, 32)
            @test (@allocated repeat_layout_steps!(graph, 256)) == 0
        end
    end
end

@testset "Detector layout on strided device buffers" begin
    source = Float32[-Inf 0.5 2; Inf 1 1.5]
    input = view(AdapterGPUArray(zeros(Float32, 4, 9)), 1:2:4, 2:3:9)
    copyto!(input, source)
    guard = typemax(UInt16)
    storage = AdapterGPUArray(fill(guard, 10, 14))
    rows, columns = 1:2:10, 2:2:14
    frame = view(storage, rows, columns)
    node = only(gpu_layout_definition(input; range=[1, 16383], rounding="nearest_even",
        output_element_type="uint16").nodes)
    target = AdaptiveOpticsSim.Backends.compute_device(frame)
    owner = AlgorithmGraphs.prepare_graph_node(AlgorithmGraphs.DetectorFrameLayoutNode,
        node.config, node.props, (; detector_frame=input), (; frame), (;), target)
    expected = fill(guard, size(storage))
    visible = view(expected, rows, columns)
    fill!(visible, 0)
    visible[2:3, 3:5] .= UInt16[1 2 4; 16383 2 4]
    AlgorithmGraphs.step_graph_node!(owner)
    adapter_gpu_synchronize()
    @test Array(storage) == expected
    AlgorithmGraphs.reset_graph_node!(owner)
    adapter_gpu_synchronize()
    fill!(visible, 0)
    @test Array(storage) == expected
end
