include("cameras.jl")
using Random
const AG = AlgorithmGraphs

# Dedicated replay only. The unrequested standalone buffers are private,
# with no pixel nodes, delayed links, response graphs or other observers.
struct Selected{G,P,S}
    graph::G
    publication::P
    state::S
    width::Int
    counts::Vector{Int}
    cancel::Ref{Bool}
end

function selected(plant, width)
    p = plant.propagation
    @assert keys(plant.graphs) == (:scc, :low)
    @assert length(p.graph.nodes) == 1 && length(p.publication) == 3
    @assert p.graph.target isa B.HostComputeDevice
    @assert all(!haskey(obs, :response) for obs in plant.observations)
    prop = Selected(p.graph, p.publication, p.state, width, zeros(Int, 4), Ref(false))
    return replace_propagation(plant, prop)
end

function replace_propagation(x, p)
    return PreparedExternalPupil(x.graphs, x.exposures, x.pupil_opd, x.pupil_amplitude,
        x.observations, x.input_names, p, x.exposure_execution, x.state)
end

function suffix!(branch, geometry, source, check)
    t = trains._scalar_train(branch.owner)
    wf = t.workspace.wavefront
    trains._restore_wavefront_geometry!(wf, geometry)
    copyto!(wf.field, source)
    trains._enqueue_train_suffix!(branch, branch.owner, check)
    trains._finish_optical_train!(wf, t.output, t.finish)
end

function AG._propagate_external_pupil!(p::Selected, plant, start, stop)
    AG._stage_external_branches!(plant)
    owner = AG.prepared_graph_node(p.graph, :propagation)
    p.state.shared = AG._shared_prefix_inputs_match(owner, false)
    p.state.shared || return false
    period = plant.exposures.scc.duration_ns
    chop = plant.observations.scc.chopping
    index(t) = AG._chopped_image_kind(chop, t, period) == :fringed ? 1 : 2
    a, b = index(start), index(stop - 1)
    ids = a == b ? (3, a) : (3, a, b)
    function enqueue(_, nodes)
        prefix = trains._scalar_train(owner.prefix)
        check = trains._train_checkpoint(prefix)
        trains._propagate_train_field!(owner.prefix, prefix.workspace.execution)
        p.counts[1] += 1
        lanes!(length(ids), p.width) do _, j
            i = ids[j]
            p.cancel[] && j == 2 && throw(InterruptException())
            suffix!(owner.branches[i], owner.geometry, prefix.workspace.wavefront.field, check)
            p.counts[i+1] += 1
        end
    end
    AG._submit_graph_step!(p.graph, Base.tail(p.graph.nodes), enqueue)
    AG._finish_pending_graph_step!(p.graph, () -> foreach(ids) do i
        src, dest = p.publication[i]
        copyto!(dest, src)
    end)
    return true
end

function prepare_chop(amp, phase)
    low, f, u = map(name -> prepare_plane(root, amp, name), ("llowfs", "scc", "scc_unfringed"))
    plant = prepare_external_pupil((scc=f.graph, low=low.graph);
        exposure_durations=(scc=ModelDuration(4), low=ModelDuration(2)),
        observations=(scc=(output=:intensity, sampling_node=:optics,
            chopping=(unfringed=u.graph, initial_phase=phase)),
            low=(output=:intensity, sampling_node=:optics)))
    @assert !isnothing(plant.propagation)
    return plant, abs(f.scale)
end

# Two ±12 λ/D satellites from a sinusoidal phase grating. Measure both
# after a single read of the whole SCC image, even for a clipped control ROI.
function photometry(image, scale)
    n = size(image, 1)
    c = n ÷ 2 + 1
    r = ceil(Int, 1.5scale)
    return map((-1, 1)) do sign
        x = c + sign * round(Int, 12scale)
        @assert abs(x - c) - r > 6scale
        rows, cols = x-r:x+r, c-r:c+r
        checkbounds(image, rows, cols)
        region = @view image[rows, cols]
        flux = sum(region)
        @assert flux > 0
        return (flux, dot(rows, vec(sum(region; dims=2))) / flux,
            dot(cols, vec(sum(region; dims=1))) / flux)
    end
end

const ordinary = ((0,2,1,1), (2,2,2,1), (4,2,3,1), (6,2,4,1))
const crossed = ((0,2,1,1), (2,1,2,1), (3,2,3,1), (5,1,4,1),
    (6,2,5,1), (10,2,7,1), (12,2,8,2), (14,2,9,2))

function replay!(emit, x, amp, fields, schedule)
    reset_external_pupil!(x)
    for (t, span, seq, gen) in schedule
        @assert step_external_pupil!(emit, x, fields[1 + (seq > 2)], amp,
            ModelTimestamp(t), ModelDuration(span); domain=ntuple(_ -> UInt8(1), 16),
            generation=UInt64(gen), sequence=UInt64(seq), lost_samples=UInt64(seq >= 7))
    end
end

function record(x, amp, fields, schedule, scale)
    frames = NamedTuple[]
    replay!(x, amp, fields, schedule) do name, image, m
        rng = Xoshiro(100m.generation + 2m.sequence + (name == :low))
        readout = image .+ 1e-12 .* randn(rng, size(image))
        spots = name == :scc ? photometry(readout, scale) : ()
        push!(frames, (; name, m, image=copy(image), readout, spots))
    end
    return frames
end

function compare_frames(ref, actual)
    @test length(actual) == length(ref)
    for (x, y) in zip(ref, actual)
        @test (x.name, x.m) == (y.name, y.m)
        @test x.image ≈ y.image rtol=1e-10
        @test sum(x.image) ≈ sum(y.image) rtol=1e-10
        @test x.readout == y.readout
        for (a, b) in zip(x.spots, y.spots)
            @test collect(a) ≈ collect(b) rtol=1e-10
        end
    end
end

function chopped(io, phase)
    amp, opd = pupil()
    grating = 8e-8 .* cospi.(24 .* ((1:240) .- 121) ./ 240)
    fields = (opd .+ grating, grating .- opd)
    saved = deepcopy((amp, fields))
    setup = @elapsed (x, scale) = prepare_chop(amp, phase)
    serial = replace_propagation(x, nothing)
    test = selected(x, min(3, budget))
    schedule = phase == :fringed ? ordinary : crossed
    ref = record(serial, amp, fields, schedule, scale)
    @test first(ref).name == :low
    kinds = [r.m.chopped_image_kind for r in ref if r.name == :scc]
    @test first(kinds) == phase && length(unique(kinds)) == 2
    test.propagation.cancel[] = true
    @test_throws Exception record(test, amp, fields, schedule, scale)
    @test !AG.graph_step_pending(test.propagation.graph)
    test.propagation.cancel[] = false
    for (mode, owner, width) in ((:current, x, 1), (:active, selected(x, 1), 1),
            (:concurrent, test, test.propagation.width))
        p = owner.propagation
        mode == :current || fill!(p.counts, 0)
        compare_frames(ref, record(owner, amp, fields, schedule, scale))
        @test saved == (amp, fields)
        if mode == :current
            @test AG.graph_step_sequence(p.graph) == (schedule === ordinary ? 4 : 2)
        else
            @test p.counts[1] == p.counts[4] == length(schedule)
            @test sum(p.counts[2:3]) == length(schedule) + (schedule === crossed)
        end
        phase == :fringed || continue
        for spots in (false, true)
            function emit(name, image, m)
                spots && name == :scc && Base.donotdelete(photometry(image, scale))
                return nothing
            end
            measure(io, "chop_$(mode)_$spots", width, 1, length(ref), setup,
                    Base.summarysize(owner); trials=3) do
                replay!(emit, owner, amp, fields, ordinary)
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    open(ARGS[1], "w") do io
        println(io, header)
        for phase in (:unfringed, :fringed)
            GC.gc(true)
            chopped(io, phase)
        end
    end
end
