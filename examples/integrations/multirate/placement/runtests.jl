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
