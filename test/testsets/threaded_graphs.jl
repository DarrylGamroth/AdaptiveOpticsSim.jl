module ThreadedGraphTests

using Test
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.AlgorithmGraphs: prepared_graph_node, GraphCPUBudget,
    tune_graph_cpu, with_graph_budget, replay_graph_cpu!, GraphCPUDiagnostics,
    graph_execution_report, graph_trace, graph_timeline, reset_graph_trace!, write_graph_dot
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
    graph = prepare_algorithm_graph(definition; execution=ThreadedGraphExecution(2; scheduling),
        trace_frames=reverse_order ? 1 : 0)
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
    if reverse_order
        nodes = Dict(n.name => n for n in only(graph_trace(graph).frames).nodes)
        @test nodes[:a].published <= nodes[:c].ready
        @test max(nodes[:c].published, nodes[:b].published) <= nodes[:sum].ready
        if scheduling === :ready
            @test nodes[:c].started <= nodes[:b].finished
        else
            @test nodes[:b].published <= nodes[:c].ready
        end
    end
    @test (a.invocations, b.invocations, c.invocations) == (1, 1, 1)
    reset_graph!(graph)
    step_graph!(graph)
    @test graph_output(graph, :result) == [15]
end

function check_fanout(workers; scheduling=:ready)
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
    profile = if scheduling === :ranked
        # Only the read-only input array is shared. All owners are constructed
        # from scratch and the graph has no hidden state.
        AlgorithmGraphs.profile_graph_costs(() -> definition, definition; workers)
    end
    policy = ThreadedGraphExecution(workers; scheduling, profile)
    graph = prepare_algorithm_graph(definition; execution=policy)
    @test graph_execution_policy(graph) === policy
    if scheduling === :ranked
        cost = profile.node_ns
        ranks = first(graph.execution.schedule).schedule.queue.ranks
        report = graph_execution_report(graph)
        @test report.rank_unit === :ns && report.node_ns == cost
        @test values(report.ranks) == Tuple(ranks)
        @test length(report.edges) == 7
        @test ranks[1] == cost.root + max(cost.a + cost.double + cost.sum,
            cost.b + cost.sum, cost.c)
    end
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

function check_ranked_dispatch(profile)
    core = AlgorithmGraphs.GraphCore
    # Prepared order is a, c, b, d, previous. The delayed edge d → previous
    # must not raise d's rank. b and a occupy the initial lanes. c then
    # outranks the two unclaimed roots, even though it was released later.
    costs = (a=UInt64(1), c=UInt64(10), b=UInt64(20), d=UInt64(9), previous=UInt64(8))
    controlled = core._GraphCostProfile(profile.key, costs, 1, 1)
    policy = ThreadedGraphExecution(2; scheduling=:ranked, profile=controlled)
    graph = prepare_algorithm_graph(fixture(); execution=policy)
    lanes = graph.execution.schedule
    @test map(lane -> lane.first_job, lanes) == (3, 1)
    @test first(lanes).schedule.queue.ranks == [11, 10, 20, 9, 8]
    a, b, c, d = map(name -> prepared_graph_node(graph, name), (:a, :b, :c, :d))
    for owner in (b, c, d)
        owner.entered = Channel{Nothing}(1)
        owner.gate = Base.Event()
    end
    task = Threads.@spawn :default step_graph!(graph)
    try
        @test timedwait(() -> isready(b.entered) && isready(c.entered), 10) == :ok
        @test !isready(d.entered)
    finally
        for owner in (b, c, d)
            notify(owner.gate)
        end
    end
    @test fetch(task) === graph
    @test graph.outputs == (sum=[12], prior=[4])
    @test a.invocations == b.invocations == c.invocations == d.invocations == 1
    reset_graph!(graph)
    a.fail = b.fail = true
    err = try
        step_graph!(graph)
        nothing
    catch cause
        cause
    end
    @test err isa AlgorithmGraphs.ThreadedNodeError
    @test err.node == :a
    @test graph_failed(graph) && !graph_step_pending(graph)
    @test graph.state.delayed_values[1] == [3]
    @test iszero(c.invocations) && iszero(d.invocations)
    reset_graph!(graph)
    @test @inferred(step_graph!(graph)) === graph
    @test (@allocated step_graph!(graph)) == 0
    @test graph.outputs == (sum=[12], prior=[12])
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

function check_trace(execution)
    graph = prepare_algorithm_graph(fixture(); execution, trace_frames=2)
    report = graph_execution_report(graph)
    if report.rank_unit === :nodes
        @test report.critical_path == (:a, :c)
    end
    @test report.depth.previous == 1 && report.depth.c == 2
    @test report.parallelism_bound == 4 && report.retained_bytes > 0
    @test report.lanes == (isnothing(execution) ? 1 : 2)
    @test report.capture.a === false
    @test map(e -> e.copied_bytes, report.edges) == (0, sizeof(Int))
    @test occursin("dashed", sprint(write_graph_dot, report))
    AlgorithmGraphs.copyto_graph_input!(graph, :a, [10])
    ticket = step_graph_async!(graph)
    @test_throws ArgumentError graph_execution_report(graph)
    @test_throws ArgumentError graph_trace(graph)
    @test_throws ArgumentError reset_graph_trace!(graph)
    wait_graph_step!(ticket)
    @test graph.outputs == (sum=[12], prior=[4])
    @test (@allocated step_graph!(graph)) == 0
    @test graph.outputs == (sum=[12], prior=[12])
    step_graph!(graph)
    @test_throws DimensionMismatch graph_trace(graph; model_ns=[1])
    t = graph_trace(graph; model_ns=(10, 20))
    @test t.input_copies == 1 && t.input_bytes == sizeof(Int)
    @test t.completed == 2 && t.dropped == 1 && t.frames[2].model_ns == 20
    @test t.edges[2].committed_copy_bytes == 2sizeof(Int)
    @test length(graph_timeline(t).traceEvents) == 14
    for f in t.frames
        @test f.start <= f.submitted <= f.wait <= f.synchronized <= f.terminal
        @test !f.failed && isnothing(f.device_ns)
        for n in f.nodes
            @test f.start <= n.ready <= n.claimed <= n.started <= n.finished <=
                n.published <= f.submitted
        end
    end
    reset_graph_trace!(graph)
    @test graph_step_sequence(graph) == 3
    @test isempty(graph_trace(graph).frames) && t.frames[1].submission == 1
    prepared_graph_node(graph, :a).fail = true
    error_type = isnothing(execution) ? ErrorException : AlgorithmGraphs.ThreadedNodeError
    @test_throws error_type step_graph!(graph)
    failed = only(graph_trace(graph).frames)
    @test failed.failed && iszero(failed.submitted)
    @test only(n for n in failed.nodes if n.name === :a).failed
    @test iszero(only(n for n in failed.nodes if n.name === :c).ready)
    reset_graph!(graph)
    step_graph!(graph)
    @test graph.outputs == (sum=[12], prior=[4])
    @test graph_trace(graph).completed == 1
end

@testset "Bounded graph traces and reports" begin
    @test_throws ArgumentError prepare_algorithm_graph(fixture(); trace_frames=-1)
    @test_throws ArgumentError graph_trace(prepare_algorithm_graph(fixture()))
    check_trace(nothing)
    if Backends._cpu_worker_limit(2) == 2
        check_trace(ThreadedGraphExecution())
        check_trace(ThreadedGraphExecution(2; scheduling=:ready))
        profile = AlgorithmGraphs.profile_graph_costs(fixture, fixture(); workers=2)
        check_trace(ThreadedGraphExecution(2; scheduling=:ranked, profile))
    end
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

# Observe every disposable frame and its one-frame feedback without relying
# on clock resolution or asserting which actual kernel is slower.
struct Recorder end
AlgorithmGraphs.graph_node_ports(::Type{Recorder}, config) =
    AlgorithmGraphs.graph_node_ports(Probe, nothing)
AlgorithmGraphs.graph_node_cost_key(::Type{Recorder}, config) = config.gain
struct RecorderOwner
    input::Vector{Int}
    output::Vector{Int}
    seen::Vector{Int}
    gain::Int
end
function AlgorithmGraphs.prepare_graph_node(::Type{Recorder}, config, props,
        inputs::NamedTuple, outputs::NamedTuple, parameters::NamedTuple, target)
    return RecorderOwner(inputs.x, outputs.y, config.seen, config.gain)
end
function AlgorithmGraphs.step_graph_node!(owner::RecorderOwner)
    push!(owner.seen, only(owner.input))
    owner.output[1] = only(owner.input) * owner.gain
    return nothing
end
AlgorithmGraphs.reset_graph_node!(owner::RecorderOwner) = empty!(owner.seen)
function recording_graph(seen)
    return algorithm_graph((algorithm_node(:count, Recorder, (; gain=2, seen)),);
        delayed_links=(delayed_link(:count => :y, :count => :x, [3]),),
        outputs=(graph_output(:result, :count => :y),))
end

@testset "CPU profile identity and ranked readiness" begin
    costs = AlgorithmGraphs.profile_graph_costs
    core = AlgorithmGraphs.GraphCore
    @test_throws ArgumentError ThreadedGraphExecution(2; scheduling=:ranked)
    @test_throws ArgumentError costs(fixture, fixture(); warmup=0)
    @test_throws ArgumentError costs(fixture, fixture(); samples=2)
    if Backends._cpu_worker_limit(2) == 2
        live, scratch = Int[], Int[]
        recorded = recording_graph(live)
        recorded_profile = costs(() -> recording_graph(scratch), recorded;
            warmup=2, samples=3)
        @test isempty(live)
        @test scratch == [3, 6, 12, 24, 48]
        replay = prepare_algorithm_graph(recorded;
            execution=ThreadedGraphExecution(2; scheduling=:ranked, profile=recorded_profile))
        step_graph!(replay)
        @test live == [3] && graph_output(replay, :result) == [6]
        d = fixture()
        profile = costs(fixture, d)
        @test keys(profile.node_ns) == (:a, :c, :b, :d, :previous)
        @test costs(() -> error("cache miss"), d; cached=profile) === profile
        @test_throws ArgumentError ThreadedGraphExecution(2; scheduling=:ready, profile)
        @test_throws ArgumentError ThreadedGraphExecution(2; profile)
        policy = ThreadedGraphExecution(2; scheduling=:ranked, profile)
        if Backends._native_fftw()
            Backends.with_measured_ffts() do
                @test_throws ArgumentError prepare_algorithm_graph(d; execution=policy)
                @test costs(fixture, d; cached=profile).key != profile.key
            end
        end
        other(x) = algorithm_graph((algorithm_node(:a, Probe, x),);
            inputs=(graph_input(:input, :a => :x, [4]),))
        @test_throws ArgumentError costs(() -> other(2), other(1))
        @test_throws ArgumentError costs(() -> other([1]), other([1]))
        @test_throws ArgumentError prepare_algorithm_graph(other(1); execution=policy)
        calls = Ref(0)
        fresh = costs(other(1); cached=profile) do
            calls[] += 1
            other(1)
        end
        @test calls[] == 1 && keys(fresh.node_ns) == (:a,)
        @test_throws ArgumentError prepare_algorithm_graph(other(2);
            execution=ThreadedGraphExecution(2; scheduling=:ranked, profile=fresh))
        @test costs(() -> other(2), other(2); cached=fresh).key != fresh.key
        @test costs(fixture, d; cached=profile, samples=3).samples == 3
        if Backends._cpu_worker_limit(3) == 3
            @test_throws ArgumentError prepare_algorithm_graph(d;
                execution=ThreadedGraphExecution(3; scheduling=:ranked, profile))
        end
        deps, _ = core._graph_dependencies(d.nodes[[2, 1, 3, 4, 5]], d.links)
        @test_throws OverflowError core._graph_ranks(deps, (typemax(UInt64),
            UInt64(1), UInt64(0), UInt64(0), UInt64(0)))
        tied = core._GraphCostProfile(profile.key, map(_ -> UInt64(0), profile.node_ns), 1, 1)
        tie_graph = prepare_algorithm_graph(d;
            execution=ThreadedGraphExecution(2; scheduling=:ranked, profile=tied))
        @test map(lane -> lane.first_job, tie_graph.execution.schedule) == (1, 3)
        check_ranked_dispatch(profile)
        check_fanout(2; scheduling=:ranked)
    end
end

function correct_frame(graph, b)
    return graph.outputs.sum == [12] &&
        graph.outputs.prior == [graph_step_sequence(graph) == 1 ? 4 : 12] &&
        FFTW.get_num_threads() == b.fftw_threads && BLAS.get_num_threads() == b.blas_threads
end

@testset "CPU trial storage may vary while replay stays exact" begin
    function make(layout; gain=2, name=:count)
        config = (; gain, seen=Int[], layout)
        return algorithm_graph((algorithm_node(name, Recorder, config),);
            delayed_links=(delayed_link(name => :y, name => :x, [3]),),
            outputs=(graph_output(:result, name => :y),))
    end
    limits = (; max_cores=1, max_graph_bytes=2^24,
        verify=(g, _) -> only(g.outputs.result) == 3 * 2^Int(graph_step_sequence(g)))
    reference = make(nothing)
    trial() = make(zeros(2))
    choice = tune_graph_cpu(trial, reference, (GraphCPUBudget(),); limits...)
    @test isempty(only(reference.nodes).config.seen)
    @test_throws ArgumentError tune_graph_cpu(() -> make(zeros(2); gain=3),
        reference, (GraphCPUBudget(),); limits...)
    @test_throws ArgumentError tune_graph_cpu(() -> make(zeros(2); name=:changed),
        reference, (GraphCPUBudget(),); limits...)
    with_graph_budget(choice) do
        @test_throws ArgumentError prepare_algorithm_graph(reference; execution=choice)
        graph = prepare_algorithm_graph(trial(); execution=choice)
        step_graph!(graph)
        @test graph.outputs.result == [6]
    end
end

@testset "One-worker FFTW and BLAS search" begin
    counts() = (FFTW.get_num_threads(), BLAS.get_num_threads())
    before = counts()
    options = (; max_graph_bytes=2^24, verify=correct_frame)
    for limit in (0, Threads.nthreads(:default) + 1)
        @test_throws ArgumentError tune_graph_cpu(() -> error("unexpected trial"),
            fixture(); max_cores=limit, options...)
    end
    for (limit, widths) in ((1, (1,)), (2, (1, 2)), (3, (1, 2, 3)), (5, (1, 2, 4, 5)))
        Backends._cpu_worker_limit(limit) == limit || continue
        choice = tune_graph_cpu(fixture, fixture(); max_cores=limit, options...)
        expected = Tuple(GraphCPUBudget(; fftw_threads=f, blas_threads=b)
            for f in widths for b in widths)
        @test map(m -> m.budget, choice.measurements) == expected
        @test choice.budget in expected
        @test counts() == before
    end
    if Backends._cpu_worker_limit(2) == 2
        # Fail only after both libraries have switched to two threads.
        reject_joint(g, b) = correct_frame(g, b) && counts() != (2, 2)
        @test_throws ArgumentError tune_graph_cpu(fixture, fixture();
            options..., max_cores=2, verify=reject_joint)
        @test counts() == before
    end
end

@testset "Whole-graph CPU budget admission and selection" begin
    core = AlgorithmGraphs.GraphCore
    serial = GraphCPUBudget()
    outer = GraphCPUBudget(workers=2)
    inner = GraphCPUBudget(blas_threads=2)
    mixed = GraphCPUBudget(workers=2, blas_threads=2)
    @test_throws ArgumentError GraphCPUBudget(workers=0)
    @test_throws ArgumentError GraphCPUBudget(fftw_threads=-1)
    @test_throws ArgumentError GraphCPUBudget(blas_threads=0)
    @test_throws OverflowError GraphCPUBudget(workers=typemax(Int), fftw_threads=2)
    @test core._graph_core_count(GraphCPUBudget(fftw_threads=2, blas_threads=3)) == 3
    @test_throws ArgumentError core._check_budget(mixed, 3)
    @test_throws ArgumentError core._check_budget(
        GraphCPUBudget(workers=2, fftw_threads=2, blas_threads=2), 4)
    if Backends.fftw_threading() !== :native
        @test_throws ArgumentError core._check_budget(GraphCPUBudget(workers=2,
            fftw_threads=2), 4)
    end
    # Fix the timing evidence independently of this machine and the clock.
    measurement(b, median, tail) = core._GraphCPUMeasurement(b, median, tail, 10)
    function select(median, tail)
        core._choose_budget((measurement(serial, 125, 150), measurement(outer, 100, 110),
            measurement(inner, 101, 105), measurement(mixed, median, tail))).budget
    end
    @test select(95, 110) == mixed
    @test select(96, 100) == outer
    @test select(90, 111) == outer
    @test core._choose_budget((measurement(outer, 1, 2),
        measurement(serial, 1, 2))).budget == serial

    bytes = 2^24
    limits = (; max_cores=1, max_graph_bytes=bytes, verify=correct_frame)
    search(candidates; kw...) = tune_graph_cpu(fixture, fixture(), candidates; limits..., kw...)
    @test_throws ArgumentError search(())
    @test_throws ArgumentError search((outer,))
    @test_throws ArgumentError search((serial, serial))
    @test_throws ArgumentError search((serial, outer))
    @test_throws ArgumentError search((serial,); max_cores=Threads.nthreads(:default) + 1)
    @test_throws ArgumentError search((serial,); warmup=0)
    @test_throws ArgumentError search((serial,); samples=19)
    @test_throws ArgumentError search((serial,); samples=22)
    @test_throws ArgumentError search((serial,); expected_frames=0)
    @test_throws ArgumentError search((serial,); expected_frames=30, warmup=2)
    @test core._can_amortize(UInt64(120), UInt64(100), 105, 21)
    @test !core._can_amortize(UInt64(120), UInt64(100), 104, 21)
    @test !core._can_amortize(UInt64(90), UInt64(100), typemax(Int), 21)
    @test core._can_amortize(typemax(UInt64), UInt64(1), typemax(Int), 21)
    @test !core._confirmed_controls(mixed, (measurement(outer, 1, 2),))
    @test core._confirmed_controls(mixed, (measurement(outer, 1, 2),
        measurement(inner, 2, 3)))
    @test_throws ArgumentError search((serial,); max_graph_bytes=1,
        verify=(_, _) -> error("ran before storage admission"))
    @test_throws ArgumentError tune_graph_cpu(fixture, recording_graph(Int[]),
        (serial,); limits...)
    if Backends._cpu_worker_limit(4) == 4
        @test_throws ArgumentError search((serial, inner, mixed); max_cores=4)
        @test_throws ArgumentError search((serial, outer, mixed); max_cores=4)
        seen = GraphCPUBudget[]
        candidates = (serial, inner, outer, mixed)
        choice = search(candidates; max_cores=4, verify=(g, b) -> begin
            push!(seen, b)
            correct_frame(g, b)
        end)
        @test seen == repeat(collect(candidates); inner=26)
        @test choice.budget in candidates
        @test map(m -> m.budget, choice.measurements) == candidates
        @test all(m -> m.median_ns <= m.p95_ns && 0 < m.graph_bytes <= bytes,
            choice.measurements)
        diagnostics = GraphCPUDiagnostics()
        function staged(frames)
            empty!(seen)
            return search(reverse(candidates); diagnostics, max_cores=4, expected_frames=frames,
                verify=(g, b) -> (push!(seen, b); correct_frame(g, b)))
        end
        @test staged(1).budget == serial
        @test diagnostics.selected == serial && diagnostics.expected_frames == 1
        @test diagnostics.max_cores == 4 && diagnostics.max_graph_bytes == bytes
        reasons = Dict(row.budget => row.reason for row in diagnostics.decisions)
        @test reasons[serial] === :selected
        @test reasons[inner] === reasons[outer] === :horizon
        @test reasons[mixed] === :missing_control
        @test seen == fill(serial, 26)
        screened = staged(1000)
        confirmed = map(m -> m.budget, screened.measurements)
        @test first(confirmed) == serial && screened.budget in confirmed
        @test seen[1:31] == [fill(serial, 26); fill(inner, 5)]
        @test all(b -> count(==(b), seen) == 26, confirmed)
        @test all(b -> b in confirmed || count(==(b), seen) in (0, 5), candidates)
        @test !(mixed in seen) || (outer in confirmed && inner in confirmed)
        @test_throws ArgumentError search(candidates; max_cores=4, expected_frames=1000,
            verify=(g, b) -> b == serial)

        # Force a pilot rejection, a profile rejection and a complete
        # confirmation independently of the timing order on this host.
        decision(b) = only(filter(d -> d.budget == b, diagnostics.decisions))
        function probe(b, best)
            empty!(seen)
            check(g, budget) = (push!(seen, budget); correct_frame(g, budget))
            return core._probe_budget(fixture, check, fixture(), b, bytes, 5, 21,
                (; best, frames=1000), decision(b))
        end
        @test isnothing(probe(inner, zero(UInt64)))
        @test decision(inner).reason === :pilot && decision(inner).pilot_ns > 0
        @test seen == fill(inner, 5)
        @test isnothing(probe(outer, zero(UInt64)))
        @test decision(outer).reason === :profile && decision(outer).profile_ns > 0
        @test isempty(seen)
        @test probe(outer, typemax(UInt64)).result.budget == outer
        @test seen == fill(outer, 26)
        with_graph_budget(choice) do
            graph = prepare_algorithm_graph(fixture(); execution=choice)
            step_graph!(graph)
            @test correct_frame(graph, choice.budget)
            if choice.budget.workers == 2
                @test graph_execution_policy(graph).scheduling === :ranked
                @test_throws ArgumentError StreamGraphExecution(choice)
            end
        end
    end
end

@testset "Validated CPU replay and cache invalidation" begin
    serial = GraphCPUBudget()
    seen = Ref(0)
    verify() = (seen[] += 1; correct_frame)
    function replay!(graph, budget)
        @test iszero(graph_step_sequence(graph))
        for _ in 1:30
            step_graph!(graph)
            correct_frame(graph, budget) || return false
        end
        return true
    end
    mktempdir() do directory
        options = (; prepare_verify=verify, frames=30, workload_key="loop-A",
            cache_dir=directory, max_cores=1, max_graph_bytes=2^24)
        run!(f=replay!; kw...) = replay_graph_cpu!(f, fixture, fixture(), (serial,);
            options..., kw...)
        diagnostics = GraphCPUDiagnostics()
        @test_throws ArgumentError replay_graph_cpu!(replay!, fixture, fixture(), (1,);
            options..., diagnostics)
        first_run = run!(; diagnostics)
        @test diagnostics.cache === :no_matching_key && diagnostics.selected == serial
        @test !first_run.cache_hit && isnothing(first_run.rejected)
        @test first_run.budget == serial && length(first_run.measurements) == 1
        path = only(readdir(directory; join=true))
        record = read(path, String)
        hit = run!(; diagnostics, trace_frames=30,
                prepare_verify=() -> error("hit started a search")) do graph, budget
            valid = replay!(graph, budget)
            @test graph_trace(graph).completed == 30
            @test graph_execution_report(graph).budget == budget
            valid
        end
        @test diagnostics.cache === :hit && diagnostics.key == basename(path)
        @test only(diagnostics.decisions).reason === :cached
        @test hit.cache_hit && isempty(hit.measurements) && hit.budget == serial
        @test seen[] == 1
        @test_throws ArgumentError run!(; frames=0)
        @test_throws ArgumentError run!(; workload_key=" ")
        @test_throws ArgumentError run!(; max_cores=0)
        @test_throws ArgumentError run!(; max_graph_bytes=1)
        @test_throws ArgumentError run!(Returns(true))
        @test_throws ArgumentError run!((g, b) -> (replay!(g, b); nothing))
        @test_throws InterruptException run!((g, b) -> throw(InterruptException()))
        @test read(path, String) == record
        @test !run!(; samples=23).cache_hit
        @test !run!(; max_graph_bytes=2^23).cache_hit
        @test !run!(; workload_key="loop-B").cache_hit
        @test_throws ArgumentError run!(; expected_frames=29)
        @test !run!(; expected_frames=30).cache_hit
        @test run!(; expected_frames=30).cache_hit
        @test !run!(; expected_frames=60).cache_hit
        longer = run!(; frames=31) do graph, budget
            replay!(graph, budget)
            step_graph!(graph)
            correct_frame(graph, budget)
        end
        @test !longer.cache_hit
        for corrupt in ("", "1\tbad\n", "2\tbad\n", repeat("1", 8192), record * "!")
            write(path, corrupt)
            @test !run!(; diagnostics).cache_hit
            @test diagnostics.cache === :invalid_record
            @test read(path, String) == record
        end
        reject(g, b) = (replay!(g, b); false)
        @test_throws ArgumentError run!(reject)
        @test !ispath(path)
        @test_throws ArgumentError run!(reject)
        @test !ispath(path)
        @test_throws ArgumentError run!(; prepare_verify=() -> Returns(false))
        @test !ispath(path)
        @test_throws ArgumentError replay_graph_cpu!(replay!, fixture,
            recording_graph(Int[]), (serial,); options...)
    end

    if Backends._cpu_worker_limit(2) == 2
        mktempdir() do directory
            core = AlgorithmGraphs.GraphCore
            outer = GraphCPUBudget(workers=2)
            candidates = (serial, outer)
            controls = (; frames=30, max_cores=2, max_graph_bytes=2^24, warmup=5, samples=21)
            path = core._cpu_replay_path(directory, fixture(), candidates, "loop", controls)
            # Force the ranked path without relying on the test host's clock.
            costs = ntuple(UInt64, 5)
            core._write_cpu_record(path, candidates, (; budget=outer, costs))
            @test isnothing(core._read_cpu_record(path, candidates, 4))
            other = core._cpu_replay_path(directory, fixture(), reverse(candidates),
                "loop", controls)
            cp(path, other)
            @test isnothing(core._read_cpu_record(other, reverse(candidates), 5))
            calls = GraphCPUBudget[]
            function accept_serial!(graph, budget)
                push!(calls, budget)
                if budget == outer
                    profile = graph_execution_policy(graph).profile
                    @test keys(profile.node_ns) == keys(graph.nodes)
                    @test values(profile.node_ns) == costs
                end
                replay!(graph, budget)
                # A mismatch after the 26-step open-loop check must still reject.
                budget == outer && (graph.outputs.sum[1] += 1)
                return correct_frame(graph, budget)
            end
            diagnostics = GraphCPUDiagnostics()
            cached!() = replay_graph_cpu!(accept_serial!, fixture, fixture(), candidates;
                controls..., diagnostics, prepare_verify=() -> error("unexpected search"),
                workload_key="loop", cache_dir=directory)
            counts() = (FFTW.get_num_threads(), BLAS.get_num_threads())
            before = counts()
            fallback = cached!()
            @test calls == [outer, serial]
            @test fallback.cache_hit && fallback.rejected == outer
            @test fallback.budget == serial
            @test diagnostics.selected == serial && diagnostics.rejected == outer
            @test counts() == before
            @test isnothing(cached!().rejected)
            @test calls == [outer, serial, serial]
        end
    end
end

@testset "CPU trial isolation, replay and restoration" begin
    serial = (GraphCPUBudget(),)
    limits = (; max_cores=1, max_graph_bytes=2^24)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        FFTW.set_num_threads(2)
        BLAS.set_num_threads(2)
        counts() = (FFTW.get_num_threads(), BLAS.get_num_threads())
        @test_throws ArgumentError tune_graph_cpu(fixture, fixture(), serial;
            limits..., verify=Returns(false))
        @test counts() == (2, 2)
        @test_throws InterruptException tune_graph_cpu(fixture, fixture(), serial;
            limits..., verify=(_, _) -> throw(InterruptException()))
        @test counts() == (2, 2)
        choice = tune_graph_cpu(fixture, fixture(), serial; limits..., verify=correct_frame)
        @test counts() == (2, 2)
        @test_throws ArgumentError ThreadedGraphExecution(choice)
        @test_throws ArgumentError prepare_algorithm_graph(fixture(); execution=choice)
        @test_throws ErrorException with_graph_budget(() -> error("stop"), choice)
        @test counts() == (2, 2)
        graph = with_graph_budget(choice) do
            @test counts() == (1, 1)
            @test_throws ArgumentError with_graph_budget(counts, choice)
            concurrent = Threads.@spawn :default try
                with_graph_budget(counts, choice)
            catch e
                e
            end
            @test fetch(concurrent) isa ArgumentError
            @test_throws ArgumentError prepare_algorithm_graph(recording_graph(Int[]);
                execution=choice)
            live = prepare_algorithm_graph(fixture(); execution=choice)
            @test_throws ArgumentError prepare_algorithm_graph(fixture();
                execution=choice, reuse=live)
            @test !graph_step_pending(live) && iszero(graph_step_sequence(live))
            live
        end
        @test counts() == (2, 2)
        @test_throws ArgumentError step_graph!(graph)
        @test iszero(prepared_graph_node(graph, :a).invocations)
        @test graph_failed(graph) && !graph_step_pending(graph)
        with_graph_budget(choice) do
            reset_graph!(graph)
            step_graph!(graph)
            @test correct_frame(graph, choice.budget)
            @test (@allocated step_graph!(graph)) == 0
        end
        @test counts() == (2, 2)
    finally
        BLAS.set_num_threads(blas)
        FFTW.set_num_threads(fft)
    end
end

end
