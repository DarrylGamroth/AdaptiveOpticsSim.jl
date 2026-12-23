# Offline point parallelism diagnostic. Keep the ordinary one-thread AOS
# kernels, one independent scratch owner per task and a fixed reduction order.
include("loop.jl")
const WFS = AdaptiveOpticsSim.WavefrontSensors
struct PointCount
    length::Int
end
WFS.modulation_point_count(chunk::PointCount) = chunk.length

function chunk!(worker, input, modulation, phase, scale, first, count, factor)
    native = worker.workspace.intensity
    n = size(input.opd, 1)
    WFS._pyramid_points!(native, worker.front_end, n, PointCount(count)) do j
        WFS._modulated_pupil_field(input.amplitude, phase, modulation, first + j - 1, scale)
    end
    WFS.bin2d!(worker.output.values, native, factor)
    return nothing
end

function parallel_rate!(dest, prepared, workers, k)
    (; input, front_end) = prepared
    modulation = front_end.modulation
    count, remainder = divrem(WFS.modulation_point_count(modulation), k)
    @assert count > 0 && remainder == 0
    scale, cycles = WFS._pupil_scales(input, front_end.source, eltype(dest))
    phase = WFS._pupil_phase!(prepared.workspace.points, input.opd, cycles)
    factor = WFS.pyramid_output_sampling_factor(front_end, size(input.opd, 1))
    Threads.@threads :static for i in 1:k
        chunk!(workers[i], input, modulation, phase, scale, (i - 1) * count + 1, count, factor)
    end
    copyto!(dest, workers[1].output.values)
    for i in 2:k
        dest .+= workers[i].output.values
    end
    return dest
end

function sensor(n)
    system = plant(n, 1)
    AG.step_hil_frame!(system.boundary)
    return system.graph.nodes.pyramid.owner
end
function sweep_points(io, n)
    owner = sensor(n)
    prepared = owner.prepared
    workers = [sensor(n).prepared for _ in 1:8]
    dest = similar(prepared.output.values)
    measurements = Dict(k => Float64[] for k in (1, 2, 4, 8))
    errors = Dict(k => 0.0 for k in keys(measurements))
    x = ((1:n) .- (n + 1) / 2) ./ n
    for field in (zeros(Float32, n, n), Float32.(1e-7 .* sinpi.(2 .* (9 .* x .+ 5 .* x'))))
        copyto!(prepared.input.opd, field)
        AG.enqueue_graph_node!(owner)
        reference = copy(prepared.output.values)
        @assert all(isfinite, reference) && maximum(reference) > 0
        for k in (2, 4, 8)
            fill!(dest, NaN32)
            foreach(worker -> fill!(worker.output.values, NaN32), workers)
            parallel_rate!(dest, prepared, workers, k)
            relative = norm(dest - reference) / norm(reference)
            @assert relative < 1e-5
            errors[k] = max(errors[k], relative)
        end
    end
    # Hold the ripple fixed and rotate execution order after all paths warm up.
    GC.gc()
    for round in 1:8, k in circshift([1, 2, 4, 8], round - 1)
        start = time_ns()
        if k == 1
            AG.enqueue_graph_node!(owner)
        else
            parallel_rate!(dest, prepared, workers, k)
        end
        push!(measurements[k], (time_ns() - start) * 1e-6)
    end
    for k in (1, 2, 4, 8)
        times = measurements[k]
        values = (median(times), quantile(times, 0.95), errors[k])
        row = join((n, k, round.(values; sigdigits=7)...), ',')
        println(io, row)
        flush(io)
        println(row)
        flush(stdout)
    end
end

function run_points()
    @assert Threads.nthreads() >= 8 && B.FFTW.get_num_threads() == 1
    open(joinpath(work, "points.csv"), "w") do io
        println(io, "pupil,workers,median_ms,p95_ms,max_relative_rate_difference")
        for n in sizes
            GC.gc()
            sweep_points(io, n)
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && run_points()
