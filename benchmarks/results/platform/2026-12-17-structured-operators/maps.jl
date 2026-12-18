include("measure.jl")
using FITSIO, SHA

# These artifacts store each logical row contiguously on the FITS first axis.
function load_map(path)
    file = joinpath(simulations, path * ".fits")
    matrix = FITS(file) do f
        read(f[1])
    end
    @assert ndims(matrix) == 2 && all(isfinite, matrix)
    if device == "cpu"
        nonzeros = vec(count(!iszero, matrix; dims=1))
        unit_rows = count(axes(matrix, 2)) do j
            nonzeros[j] == 1 && maximum(view(matrix, :, j)) == 1
        end
        println(join(("matrix", path, size(matrix, 2), size(matrix, 1), sum(nonzeros),
            count(iszero, nonzeros), unit_rows, bytes2hex(open(sha256, file))), ','))
    end
    return matrix
end

# Keep the remaining dense rows intact. The two exact short cuts are a
# zero output and copying one input with unit weight.
function partition_rows(matrix)
    dense = Int[]
    source = zeros(Int32, size(matrix, 2))
    for j in axes(matrix, 2)
        row = view(matrix, :, j)
        index = findfirst(!iszero, row)
        if !isnothing(index)
            if row[index] == 1 && count(!iszero, row) == 1
                source[j] = index
            else
                push!(dense, j)
                source[j] = -length(dense)
            end
        end
    end
    return matrix[:, dense], source
end

@kernel function unpack_kernel!(out, compact, x, source)
    i = @index(Global, Linear)
    @inbounds begin
        k = source[i]
        out[i] = k < 0 ? compact[-k] : k > 0 ? x[k] : zero(eltype(out))
    end
end

function unpack!(out, compact, x, source)
    unpack_kernel!(get_backend(out), 128)(out, compact, x, source; ndrange=length(out))
    return nothing
end

function unpack!(out::Vector, compact, x, source)
    @inbounds for i in eachindex(out)
        k = source[i]
        out[i] = k < 0 ? compact[-k] : k > 0 ? x[k] : zero(eltype(out))
    end
end

function project!(out, weights, x, coefficients)
    B._enqueue_mul!(out, transpose(weights), x, coefficients)
end

if device == "cu"
    function project!(out::CUDA.CuVector, weights, x, coefficients)
        CUDA.CUBLAS.gemv!('T', coefficients.alpha, weights, x, coefficients.beta, out)
    end
end

function prepare_dense(context, out, x, matrix)
    weights = Storage(matrix)
    coefficients = B._prepare_mul_coefficients(out)
    return prepare_run(context) do
        project!(out, weights, x, coefficients)
        return nothing
    end
end

function prepare_compact(context, out, x, matrix)
    dense, source = partition_rows(matrix)
    @assert size(dense, 2) < length(out)
    rows = Storage(source)
    weights = Storage(dense)
    compact = similar(out, size(dense, 2))
    coefficients = B._prepare_mul_coefficients(out)
    return prepare_run(context) do
        isempty(compact) || project!(compact, weights, x, coefficients)
        unpack!(out, compact, x, rows)
    end
end

# Only for the small, full-column-rank least squares problems tested here.
# Fit every mode BEFORE applying the output mask, including coupled modes
# belonging to the other camera.
@kernel function solve_kernel!(out, upper, rhs, keep)
    @inbounds begin
        for i in length(out):-1:1
            residual = rhs[i]
            for j in (i + 1):length(out)
                residual -= upper[i, j] * out[j]
            end
            out[i] = residual / upper[i, i]
        end
        for i in eachindex(out)
            keep[i] || (out[i] = zero(eltype(out)))
        end
    end
end

function solve!(out, upper, rhs, keep)
    solve_kernel!(get_backend(out), 1)(out, upper, rhs, keep; ndrange=1)
end

function solve!(out::Vector, upper, rhs, keep)
    ldiv!(out, UpperTriangular(upper), rhs)
    for i in eachindex(out)
        keep[i] || (out[i] = zero(eltype(out)))
    end
end

function prepare_solve(context, out, x, q, r, mask)
    basis = Storage(Float32.(q))
    upper = Storage(Float32.(r))
    rhs = similar(out)
    keep = Storage(Vector{Bool}(mask))
    coefficients = B._prepare_mul_coefficients(out)
    return prepare_run(context) do
        project!(rhs, basis, x, coefficients)
        solve!(out, upper, rhs, keep)
        return nothing
    end
end

function check_map(label, runs, out, x, input, reference)
    copyto!(x, input)
    for (name, (run!, _)) in pairs(runs)
        fill!(out, NaN32)
        run!()
        actual = Array(out)
        err = norm(actual - reference) / norm(reference)
        println("parity,$label,$name,$err")
        @assert all(isfinite, actual) && err < 3e-4
        @assert all(iszero, actual[iszero.(reference)])
    end
end

function map_trial(io, context, label, path)
    matrix = load_map(path)
    x = Storage(zeros(Float32, size(matrix, 1)))
    out = similar(x, size(matrix, 2))
    runs = (; dense=prepare_dense(context, out, x, matrix),
        compact=prepare_compact(context, out, x, matrix))
    for phase in (0.1, 1.2)
        input = Float32[sin(phase + 0.23i) for i in eachindex(x)]
        check_map(label, runs, out, x, input, transpose(matrix) * Float64.(input))
    end
    compare(io, label, runs, 32)
end

function solve_trial(io, context, label, path)
    matrix = load_map(path * "-reconstructor")
    response = Float64.(permutedims(load_map(path * "-interaction-matrix")))
    @assert size(response) == size(matrix)
    mask = vec(any(!iszero, matrix; dims=1))
    factor = qr(response)
    q, r = Matrix(factor.Q), factor.R
    @assert cond(r) < 100
    recovery = transpose(Float64.(matrix)) * response
    residual = norm(recovery - Diagonal(Float64.(mask))) / sqrt(count(mask))
    println("recovery,$label,$(cond(r)),$residual")
    @assert residual < 3e-5
    x = Storage(zeros(Float32, size(matrix, 1)))
    out = similar(x, size(matrix, 2))
    dense = prepare_dense(context, out, x, matrix)
    solve = prepare_solve(context, out, x, q, r, mask)
    runs = all(mask) ? (; dense, solve) :
        (; dense, compact=prepare_compact(context, out, x, matrix), solve)
    for phase in (0.1, 1.2)
        coefficients = [1e-9 * sin(i + phase) for i in eachindex(out)]
        input = Float32.(response * coefficients .+
            [1e-7 * cos(phase + 0.23i) for i in eachindex(x)])
        reference = (factor \ Float64.(input)) .* mask
        check_map(label, runs, out, x, input, reference)
    end
    compare(io, label, runs, 12)
end

experiment("maps") do io, context
    for path in ("gpi2/calibration/artifacts/reconstructor",
            "revolt-classic/calibration/artifacts/interaction-matrix",
            "revolt-classic/calibration/artifacts/reconstructor",
            "revolt-copper/calibration/rtc/reconstructor")
        device == "cpu" && load_map(path)
    end
    for (name, file) in (("selection", "tweeter-selection"),
            ("routing", "tweeter-vdm-to-pdm"), ("expansion", "tweeter-active-to-full"))
        map_trial(io, context, name, "gpi2/calibration/artifacts/$file")
    end
    map_trial(io, context, "classic", "revolt-classic/calibration/artifacts/active-to-full")
    solve_trial(io, context, "dual",
        "spiders/generated/dual-calibration/scc/artifacts/scc")
    solve_trial(io, context, "fitted",
        "spiders/generated/scc-fitted-exposure-calibration/scc/artifacts/scc")
    for camera in ("llowfs", "scc")
        solve_trial(io, context, camera, "cal2/generated/calibration/$camera/artifacts/$camera")
    end
end
