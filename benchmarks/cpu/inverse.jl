isdefined(@__MODULE__, :mirror) || include("qualification.jl")

function application(p)
    (; grid, vertical, horizontal, left, right, indices, weights) = p
    T = eltype(left)
    n = length(grid.sites)
    plane = zeros(T, grid.input_size)
    field = zeros(T, grid.output_size)
    tmp = zeros(T, size(field, 1), size(plane, 2))
    rank = zeros(T, size(right, 1))
    function apply!(y, x)
        fill!(field, 0)
        for c in 1:grid.channels
            @views plane[grid.sites] .= x[(c-1)*n+1:c*n]
            for j in axes(vertical, 3)
                mul!(tmp, view(vertical, :, :, j, c), plane)
                mul!(field, tmp, view(horizontal, :, :, j, c)', one(T), one(T))
            end
        end
        for i in eachindex(y)
            y[i] = field[grid.outputs[i]]
            for k in axes(weights, 2)
                y[i] += weights[i, k] * x[indices[i, k]]
            end
        end
        mul!(rank, right, x)
        return mul!(y, left, rank, one(T), one(T))
    end
    return apply!, sum(sizeof, (plane, field, tmp, rank))
end

# Four interleaved OPD subgrids on a common circular support.
function fixture(T)
    dm = mirror(T, 6, 24)
    sites = [i for i in vec(collect(CartesianIndices((12,12)))) if
        hypot(i[1]-6.5, i[2]-6.5) < 5.5]
    outputs = [i for i in vec(collect(CartesianIndices((6,6)))) if
        hypot(i[1]-3.5, i[2]-3.5) < 3]
    grid = R.SeparableGrid((12,12), (6,6), sites, outputs, 4)
    rows = [LinearIndices((24,24))[2i[1]-a,2i[2]-b]
        for a in 0:1 for b in 0:1 for i in sites]
    G = columns(dm)[:, LinearIndices((6,6))[outputs]]
    A = G[rows, :]
    A .-= mean(A; dims=1)
    inverse = pinv(A; rtol=T(1e-4))
    inverse .-= mean(inverse; dims=2)
    Q = T[i[k]-3.5 for i in outputs, k in 1:2]
    flat = ones(T, length(rows))
    sigma = repeat(T[0.5, 1, 1.5, 2]; inner=length(sites))
    return (; grid, rows, G, A, inverse, Q, flat, sigma)
end

function trajectory(f, apply!, seed, stroke)
    (; A, G, rows) = f
    T = eltype(G)
    rng = Xoshiro(seed)
    cmd = zeros(T, size(G, 2))
    delta, sky = similar(cmd), zero(cmd)
    residual = zeros(T, 24, 24)
    field = zeros(Complex{T}, 24, 24)
    plan = plan_fft!(field)
    pupil = zeros(Bool, size(field))
    pupil[rows] .= true
    radius = [hypot(min(i,24-i),min(j,24-j)) for i in 0:23, j in 0:23]
    inner, outer = 2 .<= radius .< 4, 4 .<= radius .< 8
    clips = 0
    trace = map(1:48) do k
        sky .= T(0.92) .* sky .+ T(18e-9) .* T.(randn(rng, length(cmd)))
        residual[:] = G * (sky - cmd)
        field .= pupil .* cispi.(T(2/1.55e-6) .* residual)
        plan * field
        contrast = abs2.(field) ./ length(rows)^2
        sensed = A * (sky - cmd) + T(1e-9) .* f.sigma .* T.(randn(rng, size(A, 1)))
        apply!(delta, sensed)
        cmd .+= T(0.4) .* delta
        clips += count(>(stroke), abs.(cmd))
        clamp!(cmd, -stroke, stroke)
        (std(residual[rows]; corrected=false), mean(contrast[inner]), mean(contrast[outer]))
    end
    return (clips, sqrt(mean(abs2, first.(trace))), mean(getindex.(trace, 2)), mean(last.(trace)))
end

function assess(io, f, counts, apply!, storage, scratch, setup)
    (; A, G, inverse, Q, flat, rows) = f
    T = eltype(G)
    y = zeros(T, size(G, 2))
    function apply(x)
        fill!(y, T(NaN))
        apply!(y, x)
        @test all(isfinite, y)
        return copy(y)
    end
    trial = profile(apply!, y, flat)
    estimated = reduce(hcat, apply.(eachcol(Matrix{T}(I, size(A, 1), size(A, 1)))))
    E = estimated - inverse
    leak = norm(E * flat) / (norm(inverse) * norm(flat))
    protected = norm(Q' * E) / (norm(Q) * norm(inverse))
    @test max(leak, protected) < 1e-5
    for (seed, stroke) in ((711, 300e-9), (712, 35e-9))
        X = A * T.(randn(Xoshiro(seed+10), length(y), 32))
        noise = f.sigma .* T.(randn(Xoshiro(seed+20), size(X)))
        pred = reduce(hcat, apply.(eachcol(X)))
        @test pred ≈ estimated * X rtol=500eps(T)
        target = inverse * X
        diff = pred - target
        cmd = norm(diff) / norm(target)
        opd = norm(G[rows, :] * diff) / norm(G[rows, :] * target)
        gain = norm(estimated * noise) / norm(inverse * noise)
        metrics = trajectory(f, apply!, seed, T(stroke))
        println(io, join((T, counts..., seed, storage, scratch, setup, trial...,
            norm(E)/norm(inverse), cmd, opd, gain, leak, protected, metrics...), ','))
    end
end

function sweep(io, T)
    f = fixture(T)
    (; grid, inverse, Q, flat) = f
    assess(io, f, (:dense,0,0,0), (y,x) -> mul!(y, inverse, x), sizeof(inverse), 0, 0)
    G = Float64.(f.G[f.rows, :])
    G .-= mean(G; dims=1)
    metric = R.SeparableMetric(grid, f.sigma, G' * G / size(G, 1), size(Q,2), T)
    for (name, spec) in ((:bare, grid), (:weighted, metric)), r in (1, 3), k in (0, 8), p in (0, 4, 16)
        method = R.SeparableReconstructor(; rank=r, sparse=k, residual_rank=p)
        fit() = C.process(C.prepare(method, spec), (inverse, Q, flat))
        fit()
        setup = @elapsed product = fit()
        run!, scratch = application(product)
        assess(io, f, (name,r,k,p), run!, Base.summarysize(product), scratch, setup)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    open(ARGS[1], "w") do io
        println(io, "type,method,rank,sparse,extra,seed,bytes,scratch,fit_s,alloc,min_us,median_us,max_us,matrix,command,opd,noise,flat,protected,clips,rms_m,inner,outer")
        for T in (Float32, Float64)
            sweep(io, T)
        end
    end
end
