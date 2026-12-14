# Compare the same 512² edge join with resident and computed FFT indices.
# Run with the CUDA instrument environment. This checks code generation only.
using AdaptiveOpticsSim, CUDA, Proper, Test
const Ext = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)

function inspect_join(name, index, quadrant)
    edge = view(quadrant, index, index)
    n = length(index)
    field = CUDA.ones(ComplexF32, n, n)
    empty = Proper.DirectPhaseFactors(0f0, 1f0, false)
    kernel = Proper._propagation_join_kernel!(Proper.get_backend(field), (16, 16))
    launch() = kernel(field, empty, 1f0, ComplexF32(1), (nothing, edge), empty,
        n ÷ 2; ndrange=size(field))
    output = IOBuffer()
    CUDA.@device_code_sass io=output launch()
    CUDA.synchronize()
    loads = filter(line -> occursin(r"\bLDG\b", line), split(String(take!(output)), '\n'))
    println(name, " global loads ", length(loads))
    foreach(println, loads)
    return Array(field)
end

function main(n)
    CUDA.allowscalar(false)
    indices = Int32[min(i, n + 2 - i) for i in 1:n]
    quadrant = CuArray(Float32[i + 300j for i in 1:n÷2+1, j in 1:n÷2+1])
    reference = circshift(Array(quadrant)[indices, indices], (n ÷ 2, n ÷ 2))
    @test inspect_join("table", CuArray(indices), quadrant) == reference
    @test inspect_join("reflected", Ext.FFTReflection(n), quadrant) == reference
end

main(512)
