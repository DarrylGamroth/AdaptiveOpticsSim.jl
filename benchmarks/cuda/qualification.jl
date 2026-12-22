# Offline fitting uses the CPU fixtures. Only the prepared actions run on CUDA.
include("../cpu/inverse.jl")
include("../cpu/corrections.jl")
import CUDA
using CUDA: CuArray, @cuda, threadIdx
CUDA.allowscalar(false)

function timing(run!, count=31)
    run!()
    CUDA.synchronize()
    host = @allocated run!()
    device = CUDA.@allocated run!()
    CUDA.synchronize()
    times = map(1:count) do _
        1e6 * @elapsed begin
            run!()
            CUDA.synchronize()
        end
    end
    return (host, device, minimum(times), median(times), maximum(times))
end

function spatial_device(T, rows)
    tel = Telescope(; resolution=24, diameter=8, T, backend=Backends.CUDABackend())
    dm = DeformableMirror(tel; n_act=8, influence_width=1/8, T)
    s = dm.state
    cpu = mirror(T, 8, 24)
    coords = copy(Optics.actuator_coordinates(cpu)')
    spec = PB.SpatialSinusoidalSpecification(coords, T[0.5 0; 0 0.75; 1 0.5; 0.5 0])
    probe = PB.SpatialSinusoidalPushPull(fill(T(20e-9), 8);
        normalization=:peak, minimum_sampled_peak=1e-6)
    blocks = C.prepare(PB.ProbeBlocks(probe), C.KernelExecution(spec, CUDA.CUDABackend()))
    X = copy(C.prepare(probe, spec).modal_plan.positive_commands')
    method = R.StreamedCorrection(; rtol=T(1e-4), max_rank=8)
    args = (s.modes, nothing, blocks)
    setup() = C.prepare(method, args; block_rows=rows)
    plan = setup()
    if iszero(rows)
        @test plan.commands isa CuArray
        @test Array(plan.commands) ≈ X rtol=100eps(T)
    else
        @test plan.commands === blocks
    end
    @test size(plan.directions, 2) == 6
    M = columns(cpu)
    gain = T[1 + 0.1cos(i/20) for i in axes(M, 1)]
    g = CuArray(gain)
    reference = M + ((gain .* M - M) * X) * pinv(X; rtol=T(1e-4))
    fill!(s.coefs, T(1e-9))
    update_surface!(dm)
    buffers = (s.coefs, s.actuator_coefs, s.opd)
    before = map(Array, buffers)
    measure!(out, optic) = out .= g .* vec(optic.state.opd)
    visits = Ref(0)
    function check!(out, optic)
        i = visits[] += 1
        expected = (isodd(i) ? 1 : -1) .* X[:, cld(i, 2)]
        @test Array(s.coefs) ≈ expected rtol=100eps(T)
        measure!(out, optic)
    end
    function fail!(out, optic)
        check!(out, optic)
        visits[] == 4 && throw(InterruptException())
    end
    @test_throws InterruptException Cal._acquire_influence_correction!(fail!, dm, plan)
    @test visits[] == 4 && map(Array, buffers) == before
    visits[] = 0
    action = Cal._acquire_influence_correction!(check!, dm, plan)
    @test visits[] == 16 && map(Array, buffers) == before
    held = T.(randn(Xoshiro(35), 64)) .* T(5e-9)
    for x in (held, -held)
        @test Array(C.process(action, CuArray(x))) ≈ reference * x rtol=500eps(T)
    end
    clipped = DeformableMirror(tel; n_act=8, influence_width=1/8, T,
        actuator_model=Optics.ClippedActuators(-2e-9, 2e-9))
    c = clipped.state
    state = (c.coefs, c.actuator_coefs, c.opd)
    snapshot = map(Array, state)
    rejected = C.prepare(method, (c.modes, nothing, blocks); block_rows=rows)
    @test_throws InvalidConfiguration Cal._acquire_influence_correction!(
        (out, optic) -> error("clipped probe reached sensor"), clipped, rejected)
    @test map(Array, state) == snapshot
    preparation = timing(setup)
    acquisition = timing(() -> Cal._acquire_influence_correction!(measure!, dm, plan))
    println((; T, rows, preparation, acquisition))
end


# Incremental pool use for one warmed call. Exclude existing inputs, cached
# reservations and allocations outside the active CUDA memory pool.
function memory_peaks(run!, retained)
    # Drain retired allocations and synchronize pending frees before taking
    # the baseline. Otherwise the next allocation can release older buffers.
    CUDA.reclaim(CUDA.RECLAIM_GC)
    CUDA.synchronize()
    pool = CUDA.memory_pool(CUDA.device())
    current = CUDA.attribute(UInt64, pool, CUDA.MEMPOOL_ATTR_USED_MEM_CURRENT)
    CUDA.attribute!(pool, CUDA.MEMPOOL_ATTR_USED_MEM_HIGH, UInt64(0))
    # Linux resets only this process's RSS high-water mark with value 5.
    write("/proc/self/clear_refs", "5")
    output = run!()
    GC.@preserve output begin
        CUDA.synchronize()
        peak = CUDA.attribute(UInt64, pool, CUDA.MEMPOOL_ATTR_USED_MEM_HIGH)
        @test peak >= current + retained
        status = read("/proc/self/status", String)
        rss = parse(Int, only(match(r"VmHWM:\s*(\d+) kB", status).captures)) * 1024
        return Int(peak - current), rss
    end
end

# Match AOC benchmark/spatial.jl.
function spatial_storage(io, T, n, m, rows)
    rng = Xoshiro(35)
    spec = PB.SpatialSinusoidalSpecification(rand(rng, T, n, 2), 12rand(rng, T, m ÷ 2, 2))
    method = PB.SpatialSinusoidalPushPull(ones(T, m); normalization=:peak,
        minimum_sampled_peak=1e-5)
    blocks = C.prepare(PB.ProbeBlocks(method), C.KernelExecution(spec, CUDA.CUDABackend()))
    fit = R.StreamedCorrection(; rtol=T(1e-4), max_rank=16)
    base = CUDA.zeros(T, 32, n)
    setup() = C.prepare(fit, (base, nothing, blocks); block_rows=rows)
    plan = setup()
    @test size(plan.directions) == (n, 16)
    if iszero(rows)
        @test size(plan.commands) == (n, m)
    else
        @test plan.commands === blocks
    end
    F = CuArray(randn(rng, T, size(base)))
    probe = C.allocate_result(blocks)
    function measure!(out, j, sign)
        C.process!(probe, blocks, 2j - (sign == 1))
        mul!(out, F, probe)
    end
    acquire() = C.process(plan, measure!)
    result = acquire()
    x = CuArray(randn(rng, T, n))
    expected = F * (plan.directions * (plan.directions' * x))
    err = norm(result * x - expected) / norm(expected)
    @test err < 1000eps(T)
    commands = iszero(rows) ? sizeof(plan.commands) : 0
    factors = sizeof(plan.directions) + sizeof(plan.weights)
    preparation = timing(setup, 3)
    acquisition = timing(acquire, 3)
    println(io, join((T, n, m, rows, commands, factors, err, memory_peaks(setup, commands + factors)...,
        memory_peaks(acquire, sizeof(plan.directions))..., preparation..., acquisition...), ','))
    flush(io)
end

function device_action(model::Matrix)
    matrix = CuArray(model)
    return (y, x) -> mul!(y, matrix, x)
end

function device_action(model::R.CorrectedMap)
    A = model.model
    base = R.SeparableMap(CuArray(A.vertical), CuArray(A.horizontal); weights=CuArray(A.weights))
    S = isnothing(model.sparse) ? nothing : CUDA.CUSPARSE.CuSparseMatrixCSR(model.sparse)
    action = C.prepare(R.ResidualAction(), R.CorrectedMap(base, S,
        CuArray(model.left), CuArray(model.directions)))
    work = C.allocate_workspace(action)
    return (y, x) -> C.process!(y, work, action, x)
end

function corrections_device(io, T)
    A = Cal._factored_response(mirror(T, 4, 16).state)
    for seed in (36, 136), level in (0, 0.25, 0.6, 1)
        rng = Xoshiro(seed+100)
        X = Matrix{T}(qr(randn(rng, 16, 16)).Q) .* T(50e-9)
        truth = plant(T, seed, level)
        validation = T(30e-9) .* T.(randn(rng, 16, 24))
        noise = T(0.2e-9) .* T.(randn(rng, 256, 24))
        gain = norm(pinv(Matrix(A); rtol=T(1e-4)) * noise) / norm(noise)
        final = T(30e-9) .* T.(randn(rng, 16, 24))
        repeats = [T(0.2e-9) .* T.(randn(rng, 256, 24)) for _ in 1:3]
        for c in candidates(T, A, X, truth * X)
            apply! = device_action(c.model)
            y = CUDA.zeros(T, 256)
            function run(x)
                fill!(y, T(NaN))
                apply!(y, CuArray(x))
                return Array(y)
            end
            B = reduce(hcat, run.(eachcol(Matrix{T}(I,16,16))))
            ref = Matrix(c.model)
            @test B ≈ ref rtol=500eps(T)
            val = evaluate(B, truth, validation, noise, gain)
            @test val[1] ≈ evaluate(ref, truth, validation, noise, gain)[1] atol=500eps(T)
            @test iszero(run(zeros(T, 16)))
            for x in eachcol(final)
                @test run(x) ≈ ref * x rtol=500eps(T)
                @test run(-x) ≈ -ref * x rtol=500eps(T)
            end
            for drift in (0, 0.08), readout in repeats
                changed = plant(T, seed, level; drift)
                a = evaluate(B, changed, final, readout, gain)
                b = evaluate(ref, changed, final, readout, gain)
                @test collect(a) ≈ collect(b) rtol=5000eps(T) atol=500eps(T)
            end
            x = CuArray(X[:,1])
            stats = timing(() -> apply!(y, x))
            folded! = device_action(B)
            folded = timing(() -> folded!(y, x))
            println(io, join((T, seed, level, c.name, c.r, norm(B-ref)/norm(ref),
                stats..., folded[4], val...), ','))
        end
    end
end

# Benchmark-only CUDA realization of AOC's fitted channel and correction factors.
function scatter_channel!(plane, x, sites, channel)
    i = threadIdx().x
    if i <= length(sites)
        plane[sites[i]] = x[(channel - 1) * length(sites) + i]
    end
    return
end

function gather_channel!(y, field, outputs, x, indices, weights)
    i = threadIdx().x
    if i <= length(y)
        v = field[outputs[i]]
        for k in axes(weights, 2)
            v += weights[i, k] * x[indices[i, k]]
        end
        y[i] = v
    end
    return
end

function inverse_action(p)
    g = p.grid
    sites = CuArray(LinearIndices(g.input_size)[g.sites])
    outputs = CuArray(LinearIndices(g.output_size)[g.outputs])
    v, h, left, right, ids, weights = map(CuArray,
        (p.vertical, p.horizontal, p.left, p.right, p.indices, p.weights))
    T = eltype(left)
    plane = CUDA.zeros(T, g.input_size)
    field = CUDA.zeros(T, g.output_size)
    tmp = CUDA.zeros(T, size(field, 1), size(plane, 2))
    rank = CUDA.zeros(T, size(right, 1))
    function apply!(y, x)
        fill!(field, 0)
        for c in 1:g.channels
            @cuda threads=length(sites) scatter_channel!(plane, x, sites, c)
            for j in axes(v, 3)
                mul!(tmp, view(v, :, :, j, c), plane)
                mul!(field, tmp, view(h, :, :, j, c)', one(T), one(T))
            end
        end
        @cuda threads=length(y) gather_channel!(y, field, outputs, x, ids, weights)
        mul!(rank, right, x)
        return mul!(y, left, rank, one(T), one(T))
    end
    return apply!, sum(sizeof, (sites, outputs, v, h, left, right, ids, weights)),
        sum(sizeof, (plane, field, tmp, rank))
end

function inverse_device(io, T)
    f = fixture(T)
    (; grid, inverse, Q, flat) = f
    G = Float64.(f.G[f.rows, :])
    G .-= mean(G; dims=1)
    metric = R.SeparableMetric(grid, f.sigma, G' * G / size(G, 1), size(Q,2), T)
    x, y = CuArray(flat), CUDA.zeros(T, size(inverse, 1))
    function check(name, r, k, p, cpu!, gpu!, storage, scratch)
        function host!(out, input)
            copyto!(x, input)
            fill!(y, T(NaN))
            gpu!(y, x)
            copyto!(out, y)
        end
        ref = zeros(T, length(y))
        actual = similar(ref)
        err = maximum(1:32) do j
            input = j == 1 ? flat : T.(randn(Xoshiro(44+j), length(x)))
            host!(actual, input)
            cpu!(ref, input)
            norm(actual-ref) / max(norm(inverse) * norm(input), eps(T))
        end
        @test err < 500eps(T)
        for (seed, stroke) in ((711, 300e-9), (712, 35e-9))
            cpu = trajectory(f, cpu!, seed, T(stroke))
            gpu = trajectory(f, host!, seed, T(stroke))
            @test first(cpu) == first(gpu)
            @test collect(cpu[2:end]) ≈ collect(gpu[2:end]) rtol=500eps(T)
        end
        stats = timing(() -> gpu!(y, x))
        println(io, join((T, name, r, k, p, storage, scratch, err, stats...), ','))
    end
    check(:dense, 0, 0, 0, (y,x) -> mul!(y, inverse, x), device_action(inverse),
        sizeof(inverse), 0)
    for (name, spec) in ((:bare, grid), (:weighted, metric)), r in (1, 3),
            k in (0, 8), p in (0, 4, 16)
        method = R.SeparableReconstructor(; rank=r, sparse=k, residual_rank=p)
        product = C.process(C.prepare(method, spec), (inverse, Q, flat))
        check(name, r, k, p, first(application(product)), inverse_action(product)...)
    end
end

@testset "Calibration CUDA qualification" begin
    for T in (Float32, Float64)
        for rows in (0, 13)
            spatial_device(T, rows)
        end
        open(joinpath(only(ARGS), "spatial-$T.csv"), "w") do io
            println(io, "type,n,m,rows,commands_B,factors_B,error,setup_peak_B,setup_rss_B,acq_peak_B,acq_rss_B,setup_host_B,setup_device_B,setup_min_us,setup_median_us,setup_max_us,acq_host_B,acq_device_B,acq_min_us,acq_median_us,acq_max_us")
            for (n, m) in ((256, 32), (1024, 128), (4096, 256)), rows in (0, m ÷ 2, m)
                spatial_storage(io, T, n, m, rows)
            end
        end
        open(joinpath(only(ARGS), "corrections-$T.csv"), "w") do io
            println(io, "type,seed,level,model,rank,error,host_B,device_B,min_us,median_us,max_us,folded_us,opd,command,bias,gain,noisy")
            corrections_device(io, T)
        end
        open(joinpath(only(ARGS), "inverse-$T.csv"), "w") do io
            println(io, "type,model,rank,sparse,extra,storage,scratch,error,host_B,device_B,min_us,median_us,max_us")
            inverse_device(io, T)
        end
    end
end
