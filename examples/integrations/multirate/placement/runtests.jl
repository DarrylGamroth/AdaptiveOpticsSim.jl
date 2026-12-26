using Test
include("Placement.jl")
include("../sample_times.jl")
include("../placement_costs.jl")
include("shape_costs.jl")
using .Placement: Option, Product, Region, Budget, forecast

@testset "Whole-region placement" begin
    choice(name, cost; target=:device, tail=cost, kw...) =
        Option(; name, target, median_ns=cost, p95_ns=tail, kw...)
    function source(; count=5, bytes=10, transfer=true)
        product = transfer ? Product(; bytes, count, median_ns=2, p95_ns=3) : nothing
        return Region(; id=:opd, pinned=:device, product, writes=(:atmosphere, :mirror),
            options=(choice(:fixed, 100; device_bytes=200),))
    end
    function reader(id; pinned=:either, reads=(:opd,), writes=(id,), cost=10,
            tail=cost, workers=1)
        return Region(; id, reads, writes, pinned, options=(choice(:device, 50),
            choice(:host, cost; target=:host, tail, host_bytes=20, workers)))
    end
    limits(; cut=10, total=50, host=50, device=200, candidates=4) =
        Budget(; device_bytes=device, host_bytes=host, cut_bytes=cut,
            total_bytes=total, candidates)
    regions = (source(), reader(:fast), reader(:slow))
    result = forecast(regions, limits())
    best = result.rows[result.selected]
    @test best.choices == (:fixed, :host, :host)
    @test (best.median_ns, best.p95_ns) == (130, 135)
    @test (best.cut, best.total, best.transfers, best.host) == (10, 50, 5, 50)
    @test forecast(regions, limits(; host=49)).rows[end].reason === :host_memory
    @test forecast(regions, limits(; cut=9)).rows[end].reason === :cut
    @test forecast(regions, limits(; total=49)).rows[end].reason === :traffic
    for (r, reason) in ((reader(:x; pinned=:device), :pinned),
            (reader(:x; workers=2), :workers))
        @test forecast((source(), r), limits()).rows[end].reason === reason
    end
    @test forecast((source(; transfer=false), reader(:x)), limits()).rows[end].reason === :no_transfer
    @test forecast((source(), reader(:x; tail=50)), limits()).selected == 1
    @test_throws ArgumentError forecast(regions, limits(; candidates=3))
    @test_throws ArgumentError forecast(regions, limits(; device=199))
    @test_throws ArgumentError forecast((source(), reader(:x; writes=(:mirror,))), limits())
    @test_throws ArgumentError forecast(reverse(regions), limits())
    @test_throws ArgumentError forecast((source(), reader(:x; cost=NaN)), limits())
    @test_throws OverflowError forecast((source(; count=typemax(Int)), reader(:x)), limits())
end

@testset "Calibration before a held-out trajectory" begin
    @test refresh_count(200_000, 700_000) == 4
    @test refresh_count(200_000, 700_001) == 5
    @test refresh_count(200_000, 1_200_001) == 8 # effective and source coincide
    @test refresh_count(200_000, 2_000_000) == 12
    @test refresh_count(200_000) == 60
    @test refresh_count(175_000, 2_000_000) == 14
    @test refresh_count(175_000) == 74
    @test refresh_count(180_000, 2_000_000) == 15
    @test refresh_count(180_000) == 73
    for cadence in (125_000, 175_000, 180_000, 200_000, 250_000)
        @test refresh_count(cadence, 10_000_000) == refresh_count(cadence)
    end
    @test_throws ArgumentError refresh_count(1, 0)
    @test_throws ArgumentError refresh_count(1, 10_000_001)
    controls = [fill(1000, 18); 1200; 5000]
    base = UInt64[100, 200, 110]
    # Median of the paired changes is -20. Subtracting the two medians
    # separately reverses the sign. The last pair models a slow prefix.
    candidate = UInt64[80, 180, 10_000]
    @test shape_estimate(controls, base, candidate, 10, 60) ==
        (; median_ns=880.0, p95_ns=1056.0, delta=-2.0)
    @test shape_estimate(controls, base, base, 10, 60) ==
        (; median_ns=1000.0, p95_ns=1200.0, delta=0.0)
    @test_throws ArgumentError shape_estimate(controls[1:19], base, candidate, 10, 60)
    @test_throws ArgumentError shape_estimate(controls, base, candidate[1:2], 10, 60)
    @test_throws ArgumentError shape_estimate(controls, base, [1, NaN, 3], 10, 60)
    @test_throws ArgumentError shape_estimate(controls, base, [1, 0, 3], 10, 60)
    @test_throws ArgumentError shape_estimate(controls, base, candidate, 0, 60)
    @test_throws ArgumentError shape_estimate(controls, base, candidate, 60, 60)
    @test_throws ArgumentError shape_estimate(controls, fill(1999, 3), fill(1, 3), 10, 60)
end

include("../decision_cache.jl")
include("profiles.jl")

@testset "Independent control warmup" begin
    @test !steady_control(fill(100, 5))
    @test !steady_control(fill(100, 11))
    @test steady_control([fill(100, 5); fill(102, 5)])
    @test !steady_control([fill(100, 5); fill(103, 5)])
    @test !steady_control(repeat([fill(100, 5); fill(120, 5)], 3))
    @test steady_control([fill(90, 20); fill(120, 9); 10000])
    @test !steady_control(fill(120, 35))
    @test refresh_count(160_000) == length(union(0:160_000:9_999_999, 700_000:500_000:9_700_000))
    @test refresh_count(160_000, 2_000_000) == length(union(0:160_000:1_999_999,
        700_000:500_000:1_999_999))
end

@testset "Local probe evidence" begin
    names = (:device, :event)
    costs = [probe_cost(zeros(9), 3), probe_cost([-4.0, -3, -2, -1, 12], 7)]
    @test costs[2] == ProbeCost(-2, 12, 1, 7)
    @test shape_estimate((; median_ns=1000, p95_ns=1200), costs[2].median_ns, 60) ==
        (; median_ns=880.0, p95_ns=1056.0, delta=-2.0)
    mktempdir() do dir
        path = joinpath(dir, "costs")
        @test isnothing(load_profile(path, "a", names, 7))
        save_profile(path, "a", names, costs, 7)
        @test load_profile(path, "a", names, 7) == costs
        @test isnothing(load_profile(path, "b", names, 7))
        @test isnothing(load_profile(path, "a", reverse(names), 7))
        @test isnothing(load_profile(path, "a", names, 6))
        @test_throws ArgumentError save_profile(path, "a", names, reverse(costs), 7)
        @test_throws ArgumentError save_profile(path, "a", READER_COSTS, fill(costs[2], 5), 7)
        @test_throws ArgumentError save_profile(path, "a", names,
            [costs[1], ProbeCost(NaN, 1, 0, 1)], 7)
        @test load_profile(path, "a", names, 7) == costs
        link = joinpath(dir, "link")
        symlink(path, link)
        @test !regular_destination(link)
        @test !regular_destination(dir)
        @test isnothing(load_profile(link, "a", names, 7))
        @test_throws ArgumentError save_profile(link, "a", names, costs, 7)
        write(path, replace(read(path, String), "event" => "device"))
        @test isnothing(load_profile(path, "a", names, 7))
        write(path, repeat("a", PROFILE_LIMIT + 1))
        @test isnothing(load_profile(path, "a", names, 7))
        positive = fill(ProbeCost(10, 20, 2, 3), length(READER_COSTS))
        save_profile(path, "b", READER_COSTS, positive, 7)
        @test load_profile(path, "b", READER_COSTS, 7) == positive
        @test check_profile!(() -> true, path)
        @test isfile(path)
        @test_throws ErrorException check_profile!(() -> error("reset failed"), path)
        @test !isfile(path)
        @test usable_deltas((; median_ns=1000, p95_ns=1200), costs, 60)
        @test !usable_deltas((; median_ns=100, p95_ns=120), costs, 60)
    end
end
