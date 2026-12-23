include("common.jl")

# Independent workers own both their optical state and the previous-frame
# normalization state. Each worker repeats a common signed pair as a check.
function partitioned!(declaration, settings, target, execution, concrete, parameters,
    controller, system, commands, figure, limits, flat, reference_opd, valid,
    projection, poke; observer, pupil)
    @assert all(v -> all(iszero, v), figure) && isnothing(limits)
    modes = size(first(projection), 2)
    count = Threads.nthreads()
    workers = map(1:count) do index
        index == 1 && return (system, controller)
        plant = IC.prepare_system(declaration.path; settings, calibration=true,
            target, execution)
        check_grid(plant, settings["pupil_resolution"])
        @assert Calibration.calibration_frame!(plant, map(zero, commands)) == flat
        graph = FilterGraphs.prepare_graph(concrete; algorithms=C.FGA.algorithms())
        FilterGraphs.replace_parameters!(graph, pairs(parameters)...)
        return (plant, C.pyramid_controller_buffers(graph))
    end
    try
        ranges = [((i - 1) * modes ÷ count + 1):(i * modes ÷ count) for i in 1:count]
        @assert reduce(vcat, ranges) == 1:modes
        # Wait for every borrower before closing graphs, even if a probe fails.
        tasks = @sync map(eachindex(workers)) do i
            plant, buffers = workers[i]
            indices = [1; collect(ranges[i])]
            columns = map(mat -> mat[:, indices], projection)
            Threads.@spawn C.measure_pyramid_response!(buffers, plant,
                map(zero, commands), figure, limits, flat, reference_opd, valid,
                columns, poke; pupil)
        end
        results = fetch.(tasks)
        ref, d, rms = first(results)
        @assert norm(d[:, 1]) > 0
        for (r, matrix, scale) in results
            @assert r == ref && matrix[:, 1] == d[:, 1] && scale[1] == rms[1]
        end
        return ref, reduce(hcat, [v[2][:, 2:end] for v in results]),
            reduce(vcat, [v[3][2:end] for v in results])
    finally
        for (_, buffers) in workers[2:end]
            FilterGraphPipeWire.close_execution(buffers.graph)
        end
    end
end

function acquire(n)
    recipe = recipe_for(n)
    checked = Ref(false)
    function inspect(_, _, _, system, _)
        if !checked[]
            check_grid(system, n)
            checked[] = true
        end
    end
    seconds = @elapsed report = C.calibrate(Val(:pyramid), application, recipe,
        bundle(n); target, execution, observer=inspect)
    @assert checked[] && report["measurement_count"] == 11104 && report["mode_count"] == 1509
    println("completed ", n, " rank ", report["retained_rank"], " seconds ", seconds)
    flush(stdout)
end
for n in sizes
    GC.gc()
    println("starting ", n)
    flush(stdout)
    acquire(n)
end
