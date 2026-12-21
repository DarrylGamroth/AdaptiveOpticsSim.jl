include("budget.jl")
using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, Random, Serialization
import AdaptiveOpticsCalibration as C
const Cal = AdaptiveOpticsSim.Calibration

mirror() = DeformableMirror(Telescope(; resolution=128, diameter=8, T=Float64);
    n_act=4, influence_width=0.3, T=Float64)

function prepare_campaign(width)
    dm = mirror()
    m, n = size(dm.state.modes)
    backend = AdaptiveOpticsSim.Backends.compute_device(dm.state.opd)
    choice = C.Reconstructors.RepresentationChoice(; uses=1, max_bytes=1, max_error=0,
        requested=:factored)
    costs = (; factored=(; backend, setup=0, apply=1, error=0, bytes=1))
    fit = Cal.prepare_weighted_fit(dm, fill(1/128, m), ones(n);
        rtol=1e-10, max_iterations=60, representation=(choice, costs))
    function lane()
        field = zeros(ComplexF64, size(dm.state.opd))
        (; dm=mirror(), field, plan=plan_fft!(field), work=C.allocate_workspace(fit),
            out=C.allocate_result(fit))
    end
    prototype = lane()
    width * Base.summarysize(prototype) <= 256 * 1024^2 || error("worker storage budget exceeded")
    workers = [i == 1 ? prototype : lane() for i in 1:width]
    return (; fit, workers)
end

function trial!(w, fit, job; interrupt=false)
    (; dm, field) = w
    s = dm.state
    rng = Xoshiro(job.seed)
    sky = 1e-8 .* randn(rng, size(field))
    probe = zeros(length(s.coefs), 1)
    probe[job.column, 1] = job.amplitude
    function apply!(a)
        copyto!(s.coefs, a)
        update_surface!(dm)
        @assert s.actuator_coefs == a
        return s.actuator_coefs
    end
    reads = Ref(0)
    function expose!(dest)
        reads[] += 1
        interrupt && reads[] == 2 && throw(InterruptException())
        field .= cispi.((2 / 1.55e-6) .* (sky .+ s.opd))
        w.plan * field
        dest .= abs2.(vec(field)) ./ length(field)^2
    end
    baseline = zeros(length(s.coefs))
    response = zeros(length(field))
    try
        restored = Cal.stream_pairwise!(expose!, apply!, baseline, probe, -probe;
                samples=length(field)) do j, base, plus, minus, high, low
            @assert j == 1 && base == baseline && plus == vec(probe) && minus == -plus
            response .= (high .- low) ./ (2job.amplitude)
        end
        @assert restored == baseline && reads[] == 2
        # Synthetic direct OPD measurements, one sample of command delay.
        # Keep each screen, read noise stream and mirror history on one lane.
        trace = map(1:8) do k
            residual = circshift(sky, (k-1, 0)) .+ s.opd
            measurement = vec(residual) .+ 1e-10 .* randn(rng, length(field))
            estimate = C.process!(w.out, w.work, fit, measurement)
            command = s.coefs .- estimate.commands
            apply!(command)
            (; command, estimate=copy(estimate.commands), residual=norm(residual))
        end
        return (; job, response, trace)
    finally
        apply!(baseline)
    end
end

function campaign!(dir, jobs, team; reverse_order=false, interrupt=0)
    (; workers, fit) = team
    width = length(workers)
    for start in 1:width:length(jobs)
        ids = start:min(start+width-1, length(jobs))
        path = joinpath(dir, "batch-$start")
        if isfile(path)
            data = deserialize(path)
            @assert first.(data) == collect(ids)
            @assert [entry[2].job for entry in data] == jobs[ids]
            continue
        end
        order = reverse_order ? reverse(ids) : ids
        # At most one complete batch waits for the single writer.
        step = @NamedTuple{command::Vector{Float64}, estimate::Vector{Float64}, residual::Float64}
        result = NamedTuple{(:job, :response, :trace),Tuple{eltype(jobs),Vector{Float64},Vector{step}}}
        records = Vector{Tuple{Int,result}}(undef, length(ids))
        lanes!(length(ids), width) do lane, j
            id = order[j]
            record = trial!(workers[lane], fit, jobs[id]; interrupt=id == interrupt)
            records[id-start+1] = (id, record)
        end
        serialize(path * ".tmp", records)
        mv(path * ".tmp", path)
    end
end

function readback(dir, jobs, width)
    records = reduce(vcat, [deserialize(joinpath(dir, "batch-$i"))
        for i in 1:width:length(jobs)])
    @assert first.(records) == 1:length(jobs)
    return last.(records)
end

function full(jobs, width)
    mktempdir() do dir
        campaign!(dir, jobs, prepare_campaign(width))
    end
end

function check_campaign(io)
    jobs = [(; seed=31+mod(i, 4), column=i, amplitude=1e-8) for i in 1:16]
    push!(jobs, jobs[1])
    setup = @elapsed team = prepare_campaign(budget)
    one = prepare_campaign(1)
    w = one.workers[1]
    @test_throws ArgumentError C.process!(w.out, w.work, one.fit, w.work.rhs)
    trial!(w, one.fit, first(jobs))
    private = Base.summarysize(w)
    transient = @allocated trial!(w, one.fit, first(jobs))
    println(stderr, "private_B=$private trial_alloc_B=$transient")
    reference = [trial!(w, one.fit, job) for job in jobs]
    @test reference[1] == last(reference)
    @test reference[1].response != reference[2].response
    @test trial!(w, one.fit, merge(jobs[1], (; amplitude=2e-8))).response != reference[1].response
    mktempdir() do dir
        expected = budget == 1 ? InterruptException : CompositeException
        @test_throws expected campaign!(dir, jobs, team; interrupt=budget+1)
        @test readdir(dir) == ["batch-1"]
        @test all(w -> iszero(w.dm.state.coefs) && iszero(w.dm.state.opd), team.workers)
        campaign!(dir, jobs, team; reverse_order=true)
        @test readback(dir, jobs, budget) == reference
        changed = copy(jobs)
        changed[1] = jobs[2]
        @test_throws AssertionError campaign!(dir, changed, team)
    end
    measure(() -> full(jobs, budget), io, "campaign", budget, 1, length(jobs),
        setup, Base.summarysize(team); trials=5)
end

open(ARGS[1], "w") do io
    println(io, header)
    check_campaign(io)
end
