@testset "Paired placement decisions and amortization" begin
    modes = (:device, :device_overlap, :event)
    serial = fill(RateSample(500, 100, 10, 100), 40)
    deferred = fill(RateSample(500, 100, 10, 98), 40)
    event = fill(RateSample(550, 80, 10, 80), 40)
    samples = Dict(:device => serial, :device_overlap => deferred, :event => event)
    select(n, cost) = choose_rate_placement(modes, samples, n, cost)
    @test select(1, 0).mode == :device
    @test select(10, 160).mode == :device
    choice = select(10, 100)
    @test choice.mode == :event
    @test last(choice.predictions).amortized_ns == (550 + 80 + 9 * (10 + 80) + 100) / 10
    @test select(1, 100).predictions[1].amortized_ns == 600
    # A fast median cannot compensate for losing the tail.
    event[1:3] .= Ref(RateSample(550, 80, 10, 101))
    @test select(10, 0).mode == :device
    # A minority of expensive resets defeats the paired savings guard.
    event[1:12] .= Ref(RateSample(100, 80, 100, 80))
    choice = select(10, 0)
    @test choice.mode == :device
    @test compare_rates(last(choice.predictions), first(choice.predictions),
        10, 0).verdict == :uncertain
    event .= Ref(RateSample(500, 1000, 10, 10))
    choice = select(20, 0)
    @test choice.mode == :device
    @test compare_rates(last(choice.predictions), first(choice.predictions),
        20, 0).verdict == :first_tail
    event .= Ref(RateSample(400, 80, 10, 80))
    deferred .= Ref(RateSample(400, 81, 10, 81))
    @test select(10, 0).mode == :device_overlap
    @test_throws ArgumentError forecast(event, 0, 0)
    @test_throws ArgumentError forecast(event, 1, -1)
    @test_throws ArgumentError forecast(event[1:19], 1, 0)
    @test_throws ArgumentError RateSample(-1, 1, 1, 1)
end
