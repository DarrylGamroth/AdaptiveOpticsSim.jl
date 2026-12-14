# Test AOS's existing fixed-optics preparation without changing device policy.
include("replay.jl")
import Profile
const Ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

struct OrdinaryOptics end

function trace_allocations!(graph)
    Profile.Allocs.clear()
    Profile.Allocs.@profile sample_rate=1.0 begin
        for _ in 1:2000
            step_graph!(graph)
        end
    end
    allocations = Profile.Allocs.fetch().allocs
    @info "Replay allocations" count=length(allocations)
    for allocation in Iterators.take(allocations, 8)
        println("allocation bytes=", allocation.size, " stack=",
            join((frame.func for frame in allocation.stacktrace), " "))
    end
end

function prepare_candidate(::OrdinaryOptics, owner, target)
    return () -> Ext._step_train_execution!(owner, nothing)
end

function ordinary_relay(system, target, execution)
    eligible(node) = AG._node_type(node) <: Ext.OpticalTrainNode{Float32}
    node = only(filter(eligible, system.definition.nodes))
    owner = AG.prepared_graph_node(system.graph, AG._node_name(node))
    @assert !isnothing(owner.workspace.execution) "Device must select the prepared train"
    definition = substitute(system.definition, OrdinaryOptics(), eligible)
    return prepare_algorithm_graph(definition; target, execution)
end

function compare_relay(root)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    case = instrument_case(root, "gpi2-optical")
    target = B.compute_device(CUDA.zeros(Float32, 1))
    execution = CapturedGraphExecution()
    cpu = IC.prepare_system(case.model; target=B.HostComputeDevice(),
        execution=StreamGraphExecution()).graph
    system = IC.prepare_system(case.model; target, execution)
    ordinary = ordinary_relay(system, target, execution)
    check_instrument!(cpu, ordinary, case, "ordinary")
    reset_graph!(cpu)
    check_instrument!(cpu, system.graph, case, "prepared")
    for _ in 1:3
        step_graph!(system.graph)
        step_graph!(ordinary)
        a, b = read_frame(ordinary, case), read_frame(system.graph, case)
        @test a.frame == b.frame && a.field == b.field && a.rate == b.rate
        @test relative_error(b.science, a.science) < 5e-5
        @info "Relay comparison" error=relative_error(b.science, a.science) flux=abs(
            sum(Float64, b.science) / sum(Float64, a.science) - 1)
    end
    measure_graphs("relay", (; ordinary=runner(ordinary), prepared=runner(system.graph)))
    configured = configured_system(root, "gpi2")
    control = ordinary_relay(configured, target, execution)
    for _ in 1:3
        step_graph!(control)
        step_graph!(configured.graph)
        @test Array(graph_output(control, :frame)) == Array(graph_output(configured.graph, :frame))
        @test Array(graph_output(control, :science_relay_intensity)) ≈
            Array(graph_output(configured.graph, :science_relay_intensity)) rtol=5e-5
    end
    measure_graphs("configured", (; ordinary=runner(control), prepared=runner(configured.graph)))
    trace_allocations!(configured.graph)
end

if abspath(PROGRAM_FILE) == @__FILE__
    @testset "Prepared science relay" begin
        compare_relay(abspath(only(ARGS)))
    end
end
