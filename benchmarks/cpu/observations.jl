include("chopped.jl")

function coverage()
    amp, opd = pupil()
    grating = 8e-8 .* cospi.(24 .* ((1:240) .- 121) ./ 240)
    for branch in ("scc", "scc_unfringed")
        cam = prepare_plane(root, amp, branch)
        scale = abs(cam.scale)
        light = image_at(cam, permutedims(opd .+ grating))
        dark = image_at(cam, permutedims(opd))
        c = size(light, 1) ÷ 2 + 1
        half = floor(Int, 6scale)
        control = view(light, c-half:c+half, c-half:c+half)
        for (i, (flux, x, y)) in enumerate(photometry(light, scale))
            predicted = c + (i == 1 ? -12 : 12) * scale
            @test !(round(Int, predicted) in parentindices(control)[1])
            baseline = photometry(dark, scale)[i][1]
            println(stderr, branch, " boost=", flux / baseline,
                " offset in λ/D=", hypot(x - predicted, y - c) / scale)
            @test flux > 2baseline
            @test hypot(x - predicted, y - c) < 0.5scale
        end
    end
end

function count_submissions()
    amp, opd = pupil()
    x, _ = prepare_chop(amp, :unfringed)
    graph = x.propagation.graph
    owner = AG.prepared_graph_node(graph, :propagation)
    @test length(owner.branches) == 3
    steps = published = 0
    gen = 0
    for (t, span, seq, generation) in crossed
        before = generation == gen ? AG.graph_step_sequence(graph) : 0
        step_external_pupil!(x, opd, amp, ModelTimestamp(t), ModelDuration(span);
                domain=ntuple(_ -> UInt8(1), 16), generation=UInt64(generation),
                sequence=UInt64(seq), lost_samples=UInt64(seq >= 7)) do _, _, _
            published += 1
        end
        @test x.propagation.state.shared
        steps += AG.graph_step_sequence(graph) - before
        gen = generation
    end
    @test steps == length(crossed)
    println(stderr, "prefix=$steps suffix=$(3steps) published=$published")
end

# The same two frozen cases, each with LLOWFS and the active SCC only.
function compare_assignments(io)
    amp, opd = pupil()
    setup = @elapsed teams = ntuple(2) do _
        map(name -> prepare_plane(root, amp, name), ("llowfs", "scc"))
    end
    fields = (opd, -opd)
    refs = [image_at(teams[1][j], permutedims(fields[i])) for j in 1:2, i in 1:2]
    for mode in (:cases, :projections)
        function run!()
            if mode == :cases
                lanes!(2, 2) do _, i
                    project!(teams[i], fields[i], 1)
                end
            else
                for i in 1:2
                    project!(teams[i], fields[i], 2)
                end
            end
        end
        run!()
        for j in 1:2, i in 1:2
            @test graph_output(teams[i][j].graph, :intensity) == refs[j,i]
        end
        measure(run!, io, mode, 2, 1, 2, setup, Base.summarysize(teams); trials=5)
    end
end

coverage()
count_submissions()
open(ARGS[1], "w") do io
    println(io, header)
    compare_assignments(io)
end
