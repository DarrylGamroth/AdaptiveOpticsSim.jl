using Test
include("run.jl")

@testset "Reference and two-frame recovery" begin
    response = [1.0 0 0.2 0; 0 1 0 0; 0 0 0.75 0.25; 0 0 -0.1 1.25]
    offset = [1.0, -3, 4, 2]
    readout(p, j, h) = offset .+ p .+ h .* response[:, j]
    model = learn(readout, [-2, 2])
    @test model.response ≈ response
    @test model.offset ≈ offset
    for h in (-10, 0, 10)
        current = readout(0, 3, h)
        constant = estimates(model, current, current, :static)
        drift = estimates(model, readout(0, 3, drift_ratio * h), current, :drift)
        @test drift.full ≈ [0, 0, h, 0]
        @test constant.full ≈ [0, 0, h, 0]
        @test constant.gain[3] ≈ h
        @test constant.centered[4] ≈ -0.1h
        @test estimates(model, readout(1, 3, -h), current .+ 1, :reversal).full ≈
            [0, 0, h, 0]
        @test iszero(estimates(model, current, current, :reversal).full)
    end
end
