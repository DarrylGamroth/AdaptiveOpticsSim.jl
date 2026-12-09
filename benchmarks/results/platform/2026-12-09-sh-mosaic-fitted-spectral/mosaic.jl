# Run with "cuda" or "amdgpu" from the revision being verified.
using AdaptiveOpticsSim, LinearAlgebra, SHA, TOML, Test
include(joinpath(pkgdir(AdaptiveOpticsSim), "benchmarks", "profile_aos_gpu_plant.jl"))

function mosaic_snapshot(graph)
    owner = AlgorithmGraphs.prepared_graph_node(graph, Val(:shwfs))
    workspace = WavefrontSensors.microlens_propagation_workspace(owner.prepared.optics.propagation)
    arrays = (; (name => graph_output(graph, name)
        for name in (:surface_opd, :pupil_opd, :photon_rate, :frame))...,
        sampled_spot_cube=workspace.sampled_spot_cube)
    return Dict(string(name) => bytes2hex(sha256(reinterpret(UInt8, vec(Array(array)))))
        for (name, array) in pairs(arrays))
end

function check_mosaic(backend, record)
    BackendArray, _, _ = _backend_storage(backend)
    command, coordinates = _pdm_command(), _actuator_coordinates()
    opd = zeros(Float32, _PUPIL_RESOLUTION, _PUPIL_RESOLUTION)
    input = BackendArray(command)
    definition = _plant_definition(input, BackendArray(opd), BackendArray(coordinates); name=:gpu)
    cpu = prepare_algorithm_graph(_plant_definition(copy(command), opd, coordinates; name=:cpu))
    gpu = prepare_algorithm_graph(definition; target=compute_device(input), execution=CapturedGraphExecution())

    _replay!(gpu, 32)
    nodes = Ref{Csize_t}(0)
    graph = gpu.execution.captured.graph
    if backend == "cuda"
        CUDA.CUDACore.cuGraphGetNodes(graph, C_NULL, nodes)
    else
        AMDGPU.HIP.hipGraphGetNodes(graph, C_NULL, nodes)
    end
    @test nodes[] == (record ? 13 : 12)
    snapshots = Dict{String,Dict{String,String}}()
    for state in ("initial", "changed", "reset")
        if state != "initial"
            next_command = state == "reset" ? command : reverse(command)
            for g in (cpu, gpu)
                state == "reset" && reset_graph!(g)
                AlgorithmGraphs.copyto_graph_input!(g, :pdm_command, next_command)
            end
        end
        _complete_step!(cpu)
        _complete_step!(gpu)
        _assert_reference_frame!(Array(graph_output(cpu, Val(:frame))), gpu, state)
        snapshots[state] = mosaic_snapshot(gpu)
    end
    @test snapshots["changed"]["frame"] != snapshots["initial"]["frame"]
    @test snapshots["reset"] == snapshots["initial"]
    reference = joinpath(@__DIR__, "mosaic-$backend.toml")
    if record
        open(io -> TOML.print(io, snapshots; sorted=true), reference, "w")
    else
        @test snapshots == TOML.parsefile(reference)
    end
    bytes = @allocated _replay!(gpu, 256)
    @test iszero(bytes)
    println((; backend, native_nodes=nodes[], synchronized_steps=256, host_bytes=bytes))
end

BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
@testset "Shack–Hartmann complete plant" check_mosaic(only(ARGS), get(ENV, "AOS_RECORD_MOSAIC_BASELINE", "0") == "1")
