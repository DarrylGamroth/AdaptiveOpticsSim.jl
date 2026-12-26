@testset "Admission and held-out placement estimates" begin
    @test refresh_count(250_000) == 59
    @test refresh_count(125_000) == 99
    @test refresh_count(166_667) == 79
    @test refresh_count(100_000) == 100 # all 19 commands coincide with a sample
    @test_throws ArgumentError refresh_count(0)
    @test placement_modes(:native, 64, 16383) == [:device, :device_overlap, :event]
    @test placement_modes(:proper, 64, 16384) ==
        [:device, :device_overlap, :host_science, :host_overlap]
    @test_throws OverflowError placement_modes(:native, typemax(Int), 1)
    @test_throws ArgumentError placement_modes(:invalid, 64, 0)
    a = (; count=59, median_ns=100, p95_ns=110, peak=22)
    b = (; count=99, median_ns=140, p95_ns=160, peak=21)
    @test predict_placement(a, b, 79) == (; count=79, median_ns=120, p95_ns=135, peak=22)
    @test_throws ArgumentError predict_placement(a, b, 100)
    modes = [:device, :device_overlap, :host_science]
    estimates = Dict(:device => a, :device_overlap => (; a..., median_ns=92),
        :host_science => (; a..., median_ns=85, p95_ns=99, peak=25))
    @test placement_winner(modes, estimates, 24) === :device
    @test placement_winner(modes, estimates, 25) === :host_science
    @test_throws ArgumentError placement_winner(modes, estimates, 21)
    control = (; median_ns=100, p95_ns=113)
    predicted = Dict(:device => (; control..., p95_ns=120),
        :event => (; median_ns=90, p95_ns=110))
    observed = Dict(:device => control, :event => (; median_ns=94, p95_ns=118))
    gate = held_out_gate((:device, :event), predicted, observed, :event)
    @test !gate.promotion && !gate.accepted
    observed[:event] = (; median_ns=110, p95_ns=121)
    @test ranking_inversions((:device, :event), predicted, observed, :median_ns) == 1
end

@testset "Campaign screening and replay ownership" begin
    @test !search_campaign(1) && !search_campaign(119) && search_campaign(120)
    @test_throws ArgumentError search_campaign(0)
    ref = (; median_ns=100, p95_ns=105, total_ns=1000)
    good = (; median_ns=92, p95_ns=98, total_ns=900)
    @test advances_screen(good, ref)
    @test !advances_screen(ref, ref)
    @test advances_screen((; median_ns=4230), (; median_ns=5050))
    @test admits_campaign((good, good), (ref, ref), 11, 1000)
    @test !admits_campaign((good, good), (ref, ref), 10, 1000)
    @test !admits_campaign((good, (; good..., p95_ns=100)), (ref, ref), 100, 10)
    @test_throws ArgumentError admits_campaign((good,), (ref,), 11, 0)
    session = DeviceSession(1)
    @test fetch(@async try
        close(session)
        false
    catch e
        e isa ErrorException
    end)
    with_device_loop!(session) do loop
        @test_throws ErrorException close(session)
        @test_throws ErrorException with_device_loop!(identity, session)
        return (; loop=loop + 1)
    end
    @test session.loop == 2
    @test_throws ErrorException with_device_loop!(_ -> error("failed replay"), session)
    @test isnothing(session.loop)
    @test_throws ErrorException with_device_loop!(identity, session)
    close(session)
    close(session)
end

module QualificationTests
using Test
include("decision_cache.jl")
include("sample_times.jl")
include("campaign_costs.jl")
include("instruments/screen.jl")

const calls = Tuple{String,Int}[]
peak_used() = 1
function measure_loop(folder, name, spec, strategy, phase, trial, reference; previous)
    push!(calls, (strategy, trial))
    ns = spec.cost
    return (; valid=trial < spec.failure, peak=ns, stats=(; median_ns=ns, p95_ns=ns),
        total_ns=Float64(ns))
end

@testset "A late mismatch leaves other candidates eligible" begin
    strategies = ("whole", "omitted", "slower", "fastest")
    reference = (; digest=repeat("0", 64))
    spec(ns, failure=3) = (; loop=(; spec=(; cost=ns, failure)))
    plants = (spec(100), nothing, spec(80), spec(70, 2))
    ranked = map(plants) do plant
        isnothing(plant) && return nothing
        ns = plant.loop.spec.cost
        return (; median_ns=ns, p95_ns=ns)
    end
    decision = qualify_campaign!("", "", reference, strategies, plants, ranked,
        typemax(Int), time_ns())
    @test decision.strategy == "slower"
    @test decision.peak == 100
    @test calls == [("whole", 1), ("fastest", 1), ("fastest", 2), ("whole", 2),
        ("slower", 1), ("slower", 2)]
end
end
