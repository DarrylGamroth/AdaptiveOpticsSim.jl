include(joinpath(@__DIR__, "..", "2026-12-22-gpi2-pupils", "loop.jl"))
const WFS = AdaptiveOpticsSim.WavefrontSensors

function scratch_bytes(ws)
    p = WFS._pyramid_point_storage(ws)
    cols = p.column_fft
    tiles = isnothing(cols) || isnothing(cols.tiles) ? 0 : sizeof(cols.tiles.tile)
    second = p.pupil_field === p.focal_field ? 0 : sizeof(p.pupil_field)
    return sizeof(ws.intensity) + sizeof(p.field) + sizeof(p.focal_field) + second + tiles
end

function memory(owner)
    p = owner.prepared
    extras = isnothing(p.workers) ? 0 :
        sum(h -> scratch_bytes(h.job.workspace), p.workers.helpers)
    actual = isnothing(p.workers) ? 1 : 1 + length(p.workers.helpers)
    # Repeat the current node alone, after completing the trajectory.
    AG.enqueue_graph_node!(owner)
    bytes = @allocated for _ in 1:32
        AG.enqueue_graph_node!(owner)
    end
    return (; actual, extras, bytes, retained=Base.summarysize(p))
end

function track(system, controller, limits, constraints, master)
    layer = only(system.graph.nodes.atmosphere.owner.atmosphere.layers)
    phase = layer.generator.state.phase_rad
    @assert isapprox(phase, master; rtol=1e-5)
    copyto!(phase, master)
    mask = aperture(system)
    frames = map(1:128) do i
        t = cycle!(system, controller, limits, constraints)
        @assert t.sequence == i
        incident = rms_nm(system, :atmosphere_opd, mask)
        residual = rms_nm(system, :pupil_opd, mask)
        commands = map(copy, AG.hil_command_buffer(system.boundary))
        return (; incident, residual, commands, t.clipped, t.total)
    end
    @assert AG.model_time_sequence(system.driver) == length(frames)
    @assert frames[1].incident == frames[1].residual
    @assert all(f -> isfinite(f.residual), frames)
    info = memory(system.graph.nodes.pyramid.owner)
    return (; frames, info)
end

function run_trial(seed, fft, workers, master)
    GC.gc()
    B.set_fft_provider_threads!(fft)
    @assert B.FFTW.get_num_threads() == fft && BLAS.get_num_threads() == 1
    result = WFS.with_pyramid_workers(workers) do
        with_loop(240, seed) do system, controller, limits, constraints
            track(system, controller, limits, constraints, master)
        end
    end
    @assert result.info.actual == workers
    println((; seed, fft, workers, result.info, ms=median(f.total for f in result.frames)))
    flush(stdout)
    return result
end

function summarize(io, raw, seed, config, result, reference)
    (; frames, info) = result
    @assert getproperty.(frames, :incident) == getproperty.(reference, :incident)
    for (i, f) in enumerate(frames)
        println(raw, join((seed, config..., i, f.total, f.incident, f.residual, f.clipped), ','))
    end
    tail = frames[65:end]
    times = getproperty.(frames[17:end], :total)
    residual = mean(f -> f.residual, tail)
    incident = mean(f -> f.incident, tail)
    @assert 0 < residual < incident
    delta = getproperty.(frames, :residual) .- getproperty.(reference, :residual)
    errors = map(keys(first(frames).commands)) do key
        base = reduce(vcat, [vec(f.commands[key]) for f in reference])
        actual = reduce(vcat, [vec(f.commands[key]) for f in frames])
        norm(Float64.(base) - actual) / norm(Float64.(base))
    end
    @assert all(isfinite, errors)
    values = (median(times), quantile(times, 0.95), maximum(times), incident, residual,
        mean(delta[65:end]), maximum(abs, delta), maximum(errors))
    row = join((seed, config..., round.(values; sigdigits=8)..., sum(f -> f.clipped, frames),
        info.extras, info.retained, info.bytes), ',')
    println(io, row)
    flush(io)
    println(row)
    flush(stdout)
end

function replay(io, raw)
    @assert sizes == [240] && Threads.nthreads(:default) == 8
    println(io, "seed,fft,workers,median_ms,p95_ms,max_ms,incident_nm,residual_nm," *
        "delta_mean_nm,max_step_delta_nm,max_relative_command_l2,constraint_entries," *
        "extra_array_bytes,prepared_julia_bytes,allocated_32_calls")
    println(raw, "seed,fft,workers,frame,ms,incident_nm,residual_nm,constraint_entries")
    configs = [(1, 1), (1, 4), (8, 1), (1, 8)]
    for (i, seed) in enumerate((1, 11, 21, 31))
        B.set_fft_provider_threads!(1)
        master = copy(only(plant(240, seed).graph.nodes.atmosphere.owner.atmosphere.layers).
            generator.state.phase_rad)
        trials = Dict(config => run_trial(seed, config..., master)
            for config in circshift(configs, i - 1))
        for config in configs
            summarize(io, raw, seed, config, trials[config], trials[(1, 1)].frames)
        end
    end
end

open(joinpath(work, "summary.csv"), "w") do io
    open(joinpath(work, "frames.csv"), "w") do raw
        replay(io, raw)
    end
end
