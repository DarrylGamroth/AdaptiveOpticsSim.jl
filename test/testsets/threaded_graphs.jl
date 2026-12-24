module ThreadedGraphTests

using Test
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.AlgorithmGraphs: prepared_graph_node
import AdaptiveOpticsSim.Backends
import FFTW
using LinearAlgebra: BLAS

# The three roots share the same read-only input. Only the first feeds the
# next level. The last root also feeds a one-frame delay.
struct Probe end
function AlgorithmGraphs.graph_node_ports(::Type{Probe}, config)
    port(name, direction) = AlgorithmGraphs.graph_port_contract(name, direction, :data,
        Int, (1,), "test.threaded.count/1", :column_major)
    return (port(:x, :input), port(:y, :output))
end

mutable struct ProbeOwner
    input::Vector{Int}
    output::Vector{Int}
    invocations::Int
    fail::Bool
    task::Union{Nothing,Task}
    pause::Bool
    entered::Union{Nothing,Channel{Nothing}}
    gate::Union{Nothing,Base.Event}
end

function AlgorithmGraphs.prepare_graph_node(::Type{Probe}, config, props, inputs::NamedTuple,
        outputs::NamedTuple, parameters::NamedTuple, target)
    return ProbeOwner(inputs.x, outputs.y, 0, false, nothing, false, nothing, nothing)
end

function AlgorithmGraphs.step_graph_node!(probe::ProbeOwner)
    probe.task = current_task()
    isnothing(probe.entered) || put!(probe.entered, nothing)
    isnothing(probe.gate) || wait(probe.gate)
    probe.pause && sleep(0.01)
    probe.invocations += 1
    probe.fail && error("branch failed")
    probe.output[1] = probe.input[1] + 1
    return nothing
end

function AlgorithmGraphs.reset_graph_node!(probe::ProbeOwner)
    probe.invocations = 0
    probe.fail = false
    probe.task = nothing
    probe.entered = nothing
    probe.gate = nothing
    fill!(probe.output, -1)
    return nothing
end

struct SumProbe end
function AlgorithmGraphs.graph_node_ports(::Type{SumProbe}, config)
    port(name, direction) = AlgorithmGraphs.graph_port_contract(name, direction, :data,
        Int, (1,), "test.threaded.count/1", :column_major)
    return (port(:left, :input), port(:right, :input), port(:y, :output))
end

struct SumOwner
    left::Vector{Int}
    right::Vector{Int}
    output::Vector{Int}
end
function AlgorithmGraphs.prepare_graph_node(::Type{SumProbe}, config, props, inputs::NamedTuple,
        outputs::NamedTuple, parameters::NamedTuple, target)
    return SumOwner(inputs.left, inputs.right, outputs.y)
end
function AlgorithmGraphs.step_graph_node!(owner::SumOwner)
    owner.output[1] = owner.left[1] + owner.right[1]
end
AlgorithmGraphs.reset_graph_node!(owner::SumOwner) = fill!(owner.output, -1)

# Hold b open. The a → c path must advance without waiting for b, while the
# sum can only run after both b and c. Reverse the initial lane assignment too.
function check_release(scheduling, reverse_order)
    order = reverse_order ? (:b, :a, :c) : (:a, :b, :c)
    nodes = map(name -> algorithm_node(name, Probe, nothing), order)
    definition = algorithm_graph((nodes..., algorithm_node(:sum, SumProbe, nothing));
        inputs=(graph_input(:a, :a => :x, [2]), graph_input(:b, :b => :x, [10])),
        links=(link(:a => :y, :c => :x), link(:c => :y, :sum => :left),
            link(:b => :y, :sum => :right)),
        outputs=(graph_output(:result, :sum => :y),))
    graph = prepare_algorithm_graph(definition; execution=ThreadedGraphExecution(2; scheduling))
    a, b, c = map(name -> prepared_graph_node(graph, name), (:a, :b, :c))
    a.entered = Channel{Nothing}(1)
    b.entered = Channel{Nothing}(1)
    c.entered = Channel{Nothing}(1)
    b.gate = Base.Event()
    task = Threads.@spawn :default step_graph_async!(graph)
    try
        @test timedwait(() -> isready(a.entered) && isready(b.entered), 10) == :ok
        if scheduling === :ready
            @test timedwait(() -> isready(c.entered), 10) == :ok
        else
            @test !isready(c.entered)
        end
        @test !istaskdone(task)
    finally
        notify(b.gate)
    end
    ticket = fetch(task)
    @test graph_step_pending(graph) && iszero(graph_step_sequence(graph))
    @test_throws AlgorithmGraphError reset_graph!(graph)
    wait_graph_step!(ticket)
    @test graph_output(graph, :result) == [15]
    @test (a.invocations, b.invocations, c.invocations) == (1, 1, 1)
    reset_graph!(graph)
    step_graph!(graph)
    @test graph_output(graph, :result) == [15]
end

function check_fanout(workers)
    # A single root releases three consumers. Two direct links from a to
    # double must be counted consistently. The join reads both branches.
    nodes = map(name -> algorithm_node(name, Probe, nothing), (:root, :a, :b, :c))
    definition = algorithm_graph((nodes..., algorithm_node(:double, SumProbe, nothing),
        algorithm_node(:sum, SumProbe, nothing));
        inputs=(graph_input(:input, :root => :x, [4]),),
        links=(link(:root => :y, :a => :x), link(:root => :y, :b => :x),
            link(:root => :y, :c => :x), link(:a => :y, :double => :left),
            link(:a => :y, :double => :right), link(:double => :y, :sum => :left),
            link(:b => :y, :sum => :right)),
        outputs=(graph_output(:sum, :sum => :y), graph_output(:other, :c => :y)))
    policy = ThreadedGraphExecution(workers; scheduling=:ready)
    graph = prepare_algorithm_graph(definition; execution=policy)
    @test graph_execution_policy(graph) === policy
    @test length(graph.execution.helpers) == min(workers, 3) - 1
    @test @inferred(step_graph!(graph)) === graph
    @test graph.outputs == (sum=[18], other=[6])
    for i in 1:100
        graph_input(graph, :input)[1] = i
        fill!(graph.outputs.sum, -1)
        step_graph!(graph)
        @test graph.outputs.sum == [3 * (i + 2)]
    end
    @test prepared_graph_node(graph, :a).invocations == 101
    reset_graph!(graph)
    prepared_graph_node(graph, :root).fail = true
    @test_throws AlgorithmGraphs.ThreadedNodeError step_graph!(graph)
    @test graph_failed(graph) && !graph_step_pending(graph)
    @test iszero(prepared_graph_node(graph, :a).invocations)
    reset_graph!(graph)
    graph_input(graph, :input)[1] = 1
    step_graph!(graph)
    @test graph.outputs == (sum=[9], other=[3])
end

function check_interrupted_wait(hold_caller)
    # Only a can release c. Park the other lane in the scheduler while a
    # owns the input, then interrupt that condition wait from its notifier.
    roots = hold_caller ? (:a, :b) : (:b, :a)
    nodes = map(name -> algorithm_node(name, Probe, nothing), (roots..., :c))
    definition = algorithm_graph(nodes;
        inputs=(graph_input(:a, :a => :x, [1]), graph_input(:b, :b => :x, [2])),
        links=(link(:a => :y, :c => :x),),
        outputs=(graph_output(:result, :c => :y),))
    execution = ThreadedGraphExecution(2; scheduling=:ready)
    graph = prepare_algorithm_graph(definition; execution)
    queue = first(graph.execution.schedule).schedule.queue
    a = prepared_graph_node(graph, :a)
    a.gate = Base.Event()
    task = Threads.@spawn :default begin
        try
            step_graph!(graph)
            nothing
        catch err
            err
        end
    end
    function interrupt_waiter()
        @lock queue.changed begin
            return notify(queue.changed, InterruptException(); error=true) == 1
        end
    end
    stopped() = @lock queue.changed queue.stopped
    try
        @test timedwait(interrupt_waiter, 10) == :ok
        @test timedwait(stopped, 10) == :ok
        @test !istaskdone(task)
    finally
        notify(a.gate)
    end
    err = fetch(task)
    @test (hold_caller ? err.ex : err) isa InterruptException
    @test graph_failed(graph) && !graph_step_pending(graph)
    @test iszero(prepared_graph_node(graph, :c).invocations)
    @test a.invocations == 1
    reset_graph!(graph)
    step_graph!(graph)
    @test graph_output(graph, :result) == [3]
end

function fixture()
    input = [10]
    nodes = map(name -> algorithm_node(name, Probe, nothing), (:c, :a, :b, :d, :previous))
    return algorithm_graph(nodes;
        inputs=map(name -> graph_input(name, name => :x, input), (:a, :b, :d)),
        links=(link(:a => :y, :c => :x),),
        delayed_links=(delayed_link(:d => :y, :previous => :x, [3]),),
        outputs=(graph_output(:sum, :c => :y), graph_output(:prior, :previous => :y)))
end

@testset "CPU graph admission and fixed dependency levels" begin
    @test_throws ArgumentError ThreadedGraphExecution(1)
    @test_throws ArgumentError prepare_algorithm_graph(fixture();
        execution=ThreadedGraphExecution(Threads.nthreads(:default) + 1))
    if Backends._cpu_worker_limit(2) < 2
        @test_throws ArgumentError prepare_algorithm_graph(fixture();
            execution=ThreadedGraphExecution())
    else
        execution = ThreadedGraphExecution()
        serial = prepare_algorithm_graph(fixture())
        graph = prepare_algorithm_graph(fixture(); execution)
        @test map(graph.execution.schedule) do batch
            map(job -> AlgorithmGraphs.GraphCore._node_name(job.node), batch)
        end == ((:a, :b), (:d, :previous), (:c,))
        # c is ready as soon as a finishes. The static barrier also waits for b,
        # then completes the rest of the first level before c.
        b = prepared_graph_node(graph, :b)
        b.pause = true
        ticket = step_graph_async!(graph)
        @test graph_step_pending(graph)
        @test !isnothing(b.task) && b.task !== current_task()
        @test b.invocations == 1
        @test_throws AlgorithmGraphError reset_graph!(graph)
        wait_graph_step!(ticket)
        @test graph_output(graph, :sum) == [12]
        @test graph_output(graph, :prior) == [4]
        b.pause = false
        step_graph!(graph)
        @test graph_output(graph, :prior) == [12]
        @test b.task === prepared_graph_node(graph, :previous).task
        @test graph_step_sequence(graph) == 2

        for failed in ((:a,), (:b,), (:a, :b), (:previous,), (:c,))
            reset_graph!(graph)
            for name in failed
                prepared_graph_node(graph, name).fail = true
            end
            b.pause = true
            err = try
                step_graph!(graph)
                nothing
            catch cause
                cause
            end
            @test err isa AlgorithmGraphs.ThreadedNodeError
            @test err.node == first(failed)
            @test err.cause.ex isa ErrorException
            @test occursin("branch failed", sprint(showerror, err))
            @test graph_failed(graph) && !graph_step_pending(graph)
            @test iszero(graph_step_sequence(graph))
            @test graph.state.delayed_values[1] == [3]
            @test b.invocations == 1
            @test prepared_graph_node(graph, :c).invocations == Int(:c in failed)
            @test_throws AlgorithmGraphError step_graph!(graph)
            reset_graph!(graph)
            b.pause = false
            reset_graph!(serial)
            step_graph!(serial)
            step_graph!(graph)
            @test graph.outputs == serial.outputs
        end

        ready = prepare_algorithm_graph(fixture();
            execution=ThreadedGraphExecution(2; scheduling=:ready))
        for candidate in (graph, ready), library in (FFTW, BLAS)
            policy = graph_execution_policy(candidate)
            try
                library.set_num_threads(2)
                @test_throws ArgumentError prepare_algorithm_graph(fixture(); execution=policy)
                @test_throws ArgumentError step_graph!(candidate)
                @test library.get_num_threads() == 2
            finally
                library.set_num_threads(1)
            end
            reset_graph!(candidate)
        end
        if Backends._cpu_worker_limit(4) == 4
            wide = prepare_algorithm_graph(fixture(); execution=ThreadedGraphExecution(4))
            @test length(wide.execution.helpers) == 3
            step_graph!(wide)
            @test wide.outputs == serial.outputs
            @test length(unique(prepared_graph_node(wide, name).task
                for name in (:a, :b, :d, :previous))) == 4
        end
    end
end

@testset "CPU readiness, joins and failure recovery" begin
    @test_throws ArgumentError ThreadedGraphExecution(2; scheduling=:unknown)
    if Backends._cpu_worker_limit(2) == 2
        for scheduling in (:levels, :ready), reverse_order in (false, true)
            check_release(scheduling, reverse_order)
        end
        for workers in 2:Backends._cpu_worker_limit(4)
            check_fanout(workers)
        end
        check_interrupted_wait(false)
        check_interrupted_wait(true)
        execution = ThreadedGraphExecution(2; scheduling=:ready)
        chain = algorithm_graph(map(name -> algorithm_node(name, Probe, nothing), (:a, :b));
            inputs=(graph_input(:input, :a => :x, [5]),),
            links=(link(:a => :y, :b => :x),),
            outputs=(graph_output(:result, :b => :y),))
        single = prepare_algorithm_graph(chain; execution)
        @test isempty(single.execution.helpers)
        step_graph!(single)
        @test graph_output(single, :result) == [7]
        graph = prepare_algorithm_graph(fixture(); execution)
        serial = prepare_algorithm_graph(fixture())
        for failed in ((:a,), (:b,), (:a, :b), (:previous,), (:c,))
            reset_graph!(graph)
            for name in failed
                prepared_graph_node(graph, name).fail = true
            end
            # Both roots are reserved before dispatch. Make the first report
            # later than the second and check stable failure attribution.
            prepared_graph_node(graph, :a).pause = true
            err = try
                step_graph!(graph)
                nothing
            catch cause
                cause
            end
            @test err isa AlgorithmGraphs.ThreadedNodeError
            @test err.node == first(failed)
            @test isnothing(first(graph.execution.schedule).schedule.queue.failure)
            @test graph_failed(graph) && !graph_step_pending(graph)
            @test iszero(graph_step_sequence(graph))
            @test graph.state.delayed_values[1] == [3]
            @test prepared_graph_node(graph, :a).invocations == 1
            @test prepared_graph_node(graph, :b).invocations == 1
            if :a in failed
                @test iszero(prepared_graph_node(graph, :c).invocations)
            end
            @test_throws AlgorithmGraphError step_graph!(graph)
            reset_graph!(graph)
            prepared_graph_node(graph, :a).pause = false
            reset_graph!(serial)
            for _ in 1:3
                step_graph!(serial)
                step_graph!(graph)
                @test graph.outputs == serial.outputs
            end
        end
    end
end

end
