function replay_batch!(replay, count)
    for _ in 1:count
        replay()
    end
    return nothing
end

function replay_bytes(replay, count)
    CUDA.synchronize()
    host = @allocated replay_batch!(replay, count)
    CUDA.synchronize()
    device = CUDA.@allocated replay_batch!(replay, count)
    CUDA.synchronize()
    return (; host, device)
end

function elapsed_us(replay, count)
    CUDA.synchronize()
    start = time_ns()
    replay_batch!(replay, count)
    CUDA.synchronize()
    return (time_ns() - start) / (1000 * count)
end

# Alternate which graph goes first. Twelve rotations balance 2, 3 and 4 paths.
function compare(scope, runners)
    for (name, runner) in pairs(runners)
        elapsed_us(runner.replay, 32)
        replay_bytes(runner.replay, 1)
        bytes = replay_bytes(runner.replay, 256)
        println(scope, " ", name, " kernels=", runner.kernels, " bytes/256=", bytes)
        @assert bytes == (host=0, device=0)
    end
    samples = zeros(length(runners), 12)
    for round in axes(samples, 2), offset in axes(samples, 1)
        index = mod1(offset + round - 1, length(runners))
        samples[index, round] = elapsed_us(runners[index].replay, 64)
    end
    for (index, name) in enumerate(keys(runners))
        times = samples[index, :]
        println(scope, " ", name, " median_us=", median(times), " samples_us=", times)
    end
    flush(stdout)
end
