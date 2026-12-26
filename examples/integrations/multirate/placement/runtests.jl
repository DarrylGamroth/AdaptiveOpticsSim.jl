using Test
include("Placement.jl")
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
