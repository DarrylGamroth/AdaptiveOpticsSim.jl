using LinearAlgebra, Statistics, Test

include("split.jl")

@testset "Pupil projection on nonorthogonal mirror maps" begin
    support = trues(3, 3)
    support[end] = false
    u = [1, -1, 1, -1, 1, -1, 1, -1, 42]
    v = [1, 1, -1, -1, 1, 1, -1, -1, -37]
    w = [1, 1, 1, 1, -1, -1, -1, -1, 55]
    fields = 1e-9 .* hcat(u .+ 3, 2u + v)
    basis = modal_basis(fields, support)
    flat = fill(1e-8, 3, 3)
    x = [2.0, -1.5]
    known = reshape(fields * x, 3, 3)
    outside = reshape(1e-9 .* (w .+ 25), 3, 3)
    for T in (Float64, Float32)
        ref = T.(flat)
        pupil = T.(flat + known + outside)
        split = split_pupil(basis, ref, pupil)
        (; modal, other, full) = split.inputs
        @test split.coefficients ≈ x atol=1e-5
        @test modal ≈ flat + known atol=2e-13
        @test other ≈ flat + outside atol=2e-13
        @test full == pupil
        @test modal + other - ref ≈ pupil atol=2e-13
        @test split.metrics.rms_other ≈ 1.0 atol=1e-5
        @test split.metrics.rms_full^2 ≈
            split.metrics.rms_modal^2 + split.metrics.rms_other^2 atol=1e-12
    end
    @test_throws ErrorException modal_basis(hcat(fields[:,1], fields[:,1]), support)
end

@testset "Flat subtraction and signed optical mixing" begin
    readout(a, b) = (; low=[91 + 7a - 3b], f=[202 + 2a + b + 5a*b],
        u=[101 - a + 3b + 2a*b])
    shots = (; modal=readout(2, 0), other=readout(0, -1), full=readout(2, -1))
    low = image_terms(readout(0, 0), shots, :low)
    scc = image_terms(readout(0, 0), shots, :scc)
    @test low == (; modal=[14], other=[3], mixed=[0], full=[17])
    @test scc == (; modal=[6], other=[2], mixed=[-6], full=[2])
    @test separate([2], [5], [2], [5]).mixed == [0.0]
    # Widen before differencing bright arms.
    @test camera_signal((; f=[2.0f8], u=[1.0f0]), :scc) == [199999999.0]
end

@testset "Distinct sampling windows" begin
    times = sample_indices(320, 16)
    @test collect(times) == collect(10:20:310)
    @test length(unique(times)) == 16
    @test_throws ArgumentError sample_indices(320, 12)
end

include("summarize.jl")
@testset "Attribution retains correlation and cancellation" begin
    x = [1.0 1 3 -2 2 3; -2 -2 -6 4 -4 -6]
    scores = attribution(x)
    @test scores[5] ≈ sqrt(10)
    @test scores[6] == 0
    @test scores[7:9] == (0.5, 1.5, -1.0)
    @test scores[11] ≈ sqrt(2.5)
    x[1, 5] += 0.1
    @test_throws AssertionError attribution(x)
end

const probe_ids = (1, 2, 29, 30)
const SLOT = 80
const FLOOR_SEEDS = (89, 90, 91, 92)
const ROTATIONS = 2
include("acquire.jl")
include("project.jl")

@testset "Window indexing and signed means" begin
    prior = joinpath(@__DIR__, "../2026-12-18-atmospheric-floor")
    @test length(prior_estimates(prior)) == 64
    @test length(unique(anchor_index(seed, r) for seed in FLOOR_SEEDS, r in 1:2)) == 8
    mktempdir() do temp
        open(joinpath(temp, "estimates-cpu.csv"), "w") do io
            println(io, "fixture")
            for seed in FLOOR_SEEDS, r in 1:2, k in 0:STRATA, b in BRANCHES, j in probe_ids
                row = (seed, r, k, 0, b, j, 1, k, 3, -1, k + 2, 0)
                println(io, join(row, ','))
            end
        end
        window_scores(temp, prior)
        summarize(temp)
        rows = read_table(joinpath(temp, "summary.csv"))
        @test length(rows) == 32
        for row in rows
            expected = Dict("odd" => 8, "even" => 9, "sampled" => 8.5, "mean_opd" => 0)
            @test parse(Float64, row[5]) ≈ expected[row[3]]
            @test parse(Float64, row[8]) ≈ expected[row[3]] + 2
            @test sum(parse.(Float64, row[10:12])) ≈ 1
        end
    end
end
