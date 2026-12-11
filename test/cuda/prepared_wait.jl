function _prepared_wait_regression_kernel!(output, rounds)
    index = CUDA.threadIdx().x
    if index <= length(output)
        value = 0.0f0
        for _ in 1:rounds
            value = muladd(value, 0.999999f0, 0.000001f0)
        end
        output[index] = value
    end
    return
end

function _prepared_wait_regression_allocation(context)
    return @allocated Backends._synchronize_prepared_device_execution_context_blocking!(context)
end

function _prepared_wait_regression_launch!(output, rounds)
    CUDA.@cuda threads=4 blocks=1 _prepared_wait_regression_kernel!(output, rounds)
    return nothing
end

@testset "CUDA prepared blocking wait allocation" begin
    # Qualified public completion after polling, including the quiet-window
    # check below. CUDA 6.6 can use its completed-stream cooperative fast path.
    # Other CUDA.jl synchronization policies need separate allocation qualification.
    rounds = 20_000_000
    output = CUDA.zeros(Float32, 4)
    context = Backends._prepare_device_execution_context(output)

    Backends._with_prepared_device_execution_context(context) do
        # Warm compilation and a completed-stream wait before measuring.
        _prepared_wait_regression_launch!(output, rounds)
        Backends._synchronize_prepared_device_execution_context_blocking!(context)
        @test all(isfinite, Array(output))
        # CUDA synchronization can also drain resources retired by earlier tests.
        CUDA.reclaim()
        @test _prepared_wait_regression_allocation(context) == 0

        # Warm the pending-kernel path, then submit another long-running tiny
        # kernel and measure only the owner's blocking wait.
        _prepared_wait_regression_launch!(output, rounds)
        Backends._synchronize_prepared_device_execution_context_blocking!(context)
        _prepared_wait_regression_launch!(output, rounds)
        @test !CUDA.isdone(context.stream)
        @test _prepared_wait_regression_allocation(context) == 0
        copied = Array(output)
        @test all(x -> isfinite(x) && x > 0.9f0, copied)
        @test all(==(first(copied)), copied)
    end

    # Exercise CUDA's quiet-window memory-refresh boundary. The sleep is outside
    # the allocation measurement; only the warmed wait after the idle interval
    # is measured.
    sleep(10.1)
    quiet_window_bytes = Backends._with_prepared_device_execution_context(context) do
        _prepared_wait_regression_allocation(context)
    end
    @test quiet_window_bytes == 0
end

_grouped_wait_host_bytes(ticket) = @allocated wait_graph_step!(ticket)

@testset "CUDA grouped stream handoff and pending completion" begin
    a, b = CUDA.CuArray(Float32[1, 2]), CUDA.CuArray(Float32[3, 4])
    definition = _grouped_modal_opd_definition(a, b, CUDA.ones(Float32, 2, 2, 2),
        CUDA.fill(true, 2, 2))
    graph = prepare_algorithm_graph(definition; target=compute_device(a),
        execution=GroupedStreamGraphExecution((:modal_a, :modal_b), (:sum,), (:first, :second)))
    scratch = CUDA.zeros(Float32, 4)
    producer = CUDA.CuStream()
    output = graph_output(graph, Val(:opd_b))
    observed = similar(output)
    CUDA.stream!(producer) do
        _prepared_wait_regression_launch!(scratch, 1)
        fill!(b, 1.0f0)
        _grouped_wait_host_bytes(step_graph_async!(graph))
        reset_graph!(graph)
        # Finish unrelated CUDA resource retirement before the measured frame.
        CUDA.reclaim()

        # A completed ticket can skip cooperative polling entirely. Exercise
        # the pending wait, including Julia event processing, before measuring.
        function pending_ticket(value)
            _prepared_wait_regression_launch!(scratch, 100_000_000)
            fill!(b, value)
            ticket = step_graph_async!(graph)
            @test !CUDA.isdone(graph.context.stream)
            return ticket
        end
        _grouped_wait_host_bytes(pending_ticket(1.0f0))
        reset_graph!(graph)

        # The secondary lane must acquire the third stream's write and publish
        # its result before reuse.
        ticket = pending_ticket(2.0f0)
        @test _grouped_wait_host_bytes(ticket) == 0
        @test CUDA.stream() === producer
        copyto!(observed, output)
        @test Array(observed) == fill(7.0f0, 2, 2)
        @test Array(only(graph.state.delayed_values)) == Array(observed)
    end
end
