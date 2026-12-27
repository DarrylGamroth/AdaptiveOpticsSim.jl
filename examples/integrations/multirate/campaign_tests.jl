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
include("campaign_costs.jl")
include("campaign_profiles.jl")
include("instruments/screen.jl")
include("instruments/image_cache.jl")
include("instruments/device_session.jl")

const calls = Tuple{String,Int}[]
function measure_loop(folder, name, spec, strategy, phase, trial, reference; previous)
    push!(calls, (strategy, trial))
    ns = spec.cost
    return (; valid=trial != spec.failure, peak=ns, stats=(; median_ns=ns, p95_ns=ns),
        total_ns=Float64(ns))
end

@testset "Bounded campaign evidence and late failures" begin
    strategies = ("whole", "fast", "slower")
    reference = (; digest=repeat("0", 64))
    plant(ns, failure=0) = (; loop=(; spec=(; cost=ns, failure)), prepare_ns=10)
    run(mode, p, trial) = qualify_candidate("", "", reference, mode, p, plant(100).loop,
        1, trial)
    bad = run("fast", plant(70, 2), 1)
    @test bad.reason === :history
    good = run("slower", plant(80), 3)
    @test good.reason === :qualified && good.peak == 100
    @test calls == [("whole", 1), ("fast", 1), ("fast", 2), ("whole", 2),
        ("whole", 3), ("slower", 3), ("slower", 4), ("whole", 4)]
    control = CampaignObservation("whole", :control, 100, 100, 0, 0, 1, 0)
    rows = [control, bad, good]
    profile = CampaignProfile(120, 2400, rows)
    @test campaign_choice(profile, 120) == "whole"
    @test campaign_choice(profile, 121) == "slower"
    @test campaign_choice(CampaignProfile(121, 2400, rows), 1) == "slower"
    @test campaign_order(strategies, profile) == ["slower", "fast"]
    mktempdir() do dir
        path = joinpath(dir, "profile")
        publish_campaign(path, "k", strategies, profile)
        @test read_campaign(path, "k", strategies).rows == rows
        @test isnothing(read_campaign(path, "changed", strategies))
        @test isnothing(read_campaign(path, "k", ("whole", "unrelated", "fast")))
        for data in ("", read(path, String) * "x", repeat("x", RECORD_LIMIT + 1))
            write(path, data)
            @test isnothing(read_campaign(path, "k", strategies))
        end
        @test_throws ErrorException publish_campaign(path, "k", strategies,
            CampaignProfile(120, 50, [control, bad]))
        @test isnothing(parse_observation("fast,qualified,NaN,2,1,1,1,0", strategies))
        @test isnothing(parse_observation("fast,qualified,1,2,0,1,1,0", strategies))
        @test isnothing(parse_observation("fast,qualified,1,2,1,1,999999999999,0", strategies))
        image = joinpath(dir, "host.so")
        trace = joinpath(dir, "trace.jl")
        for name in ("src", "ext", "examples/integrations/multirate")
            mkpath(joinpath(dir, name))
        end
        write(joinpath(dir, "Project.toml"), "")
        write(trace, "a")
        fingerprint() = image_key(dir, trace, 1; root=dir)
        key = fingerprint()
        write(image, "test")
        write(image * ".sha256", image_record(image, key))
        @test cached_image(image, key)
        @test !cached_image(image, image_key(dir, trace, 1; root=dir, cpu="other"))
        write(trace, "b")
        @test !cached_image(image, fingerprint())
        write(image, "bad")
        @test !cached_image(image, key)
    end
    truth = [(; pupil=[0f0]), (; pupil=[1f0])]
    history = deepcopy(truth)
    history[1].pupil[1] = -0f0
    @test prefix_matches(history, truth, 2:2)
    @test !prefix_matches(history, truth, 1:2)
    session = DeviceSession(0)
    for n in (3, 2)
        replay_campaign!(session, reference, n) do loop, _
            (; loop=loop + 1, valid=true, reference.digest)
        end
    end
    @test session.loop == 5
    @test_throws ErrorException replay_campaign!(session, reference, 1) do loop, _
        (; loop, valid=true, digest="changed")
    end
    @test isnothing(session.loop)
end
end
