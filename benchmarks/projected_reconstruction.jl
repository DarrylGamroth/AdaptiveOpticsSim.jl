# Run with the paired environment from docs/backend-validation-guide.md.
# Optional argument "cuda" includes the synchronized device measurement.
using LinearAlgebra
import AdaptiveOpticsCalibration as C
const R = C.Reconstructors

function latency(f, synchronize)
    for _ in 1:20
        f()
        synchronize()
    end
    host_bytes = @allocated f()
    synchronize()
    samples = zeros(1000)
    for i in eachindex(samples)
        t = time_ns()
        f()
        synchronize()
        samples[i] = (time_ns() - t) * 1e-3
    end
    sort!(samples)
    return (; median_us=samples[500], p99_us=samples[990], host_bytes)
end

function compare(device, synchronize, rank)
    # A synthetic cosine response keeps singular values well separated from
    # the cutoff. Repeating columns controls observable rank at fixed shape.
    m, n = 512, 64
    D = Float32[cospi((i - 0.5) * mod1(j, rank) / m) for i in 1:m, j in 1:n]
    x = Float32[sin(i / 8) for i in 1:m]
    input = R.ProjectedReconstructorInputs(D, Diagonal(ones(Float32, m)),
        ones(Float32, m, 1); valid=trues(m), command_modes=Matrix{Float32}(I, n, 1))
    rtol = 1f-4
    dense = C.prepare(R.ProjectedReconstructor(; rtol), R.ReconstructorSpecification(m, n, Float32))
    reference = C.process(dense, input)
    method = R.ProjectedAction(; rtol, folded=true)
    C.prepare(method, input)
    fit_bytes = @allocated C.prepare(method, input)
    fit_ms = 1000 * sort!([@elapsed C.prepare(method, input) for _ in 1:11])[6]
    plan = C.prepare(method, (input, device(D)))
    @assert C.effective_rank(plan) == rank
    matrix = device(reference.folded)
    map = C.reconstructor(plan)
    workspace = C.allocate_workspace(plan)
    out = C.allocate_result(plan)
    slopes = device(x)
    apply!() = C.process!(out, workspace, plan, slopes)
    dense!() = mul!(out, matrix, slopes)
    expected = reference.folded * x
    @assert isapprox(Array(apply!()), expected; rtol=2f-4)
    @assert isapprox(Array(dense!()), expected; rtol=2f-4)
    println((; device, rank, fit_ms, fit_bytes,
        factor_bytes=sizeof(map.commands) + sizeof(map.measurements) + sizeof(map.valid),
        workspace_bytes=sizeof(workspace.masked) + sizeof(workspace.coefficients),
        dense_bytes=sizeof(matrix), action=latency(apply!, synchronize),
        dense=latency(dense!, synchronize)))
end

BLAS.set_num_threads(1)
for rank in (8, 64)
    compare(Array, () -> nothing, rank)
end
if ARGS == ["cuda"]
    import CUDA
    CUDA.functional() || error("CUDA hardware required")
    CUDA.allowscalar(false)
    for rank in (8, 64)
        compare(CUDA.CuArray, CUDA.synchronize, rank)
    end
end
