include(joinpath(@__DIR__, "..", "2026-12-16-portable-rng", "run.jl"))
import MathDx

# Keep the same 128-bit counter as Random123. Offset addresses a block,
# so even a variable number of Poisson draws cannot cross pixel streams.
@inline function block(a::Address{MathDx.Philox4{UInt32}}, subblock::UInt32)
    offset = join_words(a.pixel, a.domain | subblock)
    return MathDx.random_block(a.generator, a.key, a.draw, offset)
end

@inline function four_words(dx::MathDx.Philox4, op, seed, draw, i)
    return block(Address(dx, seed, draw, (i - 1) % UInt32, domain(op)), 0x00000000)
end

@inline function emit!(out, dx, op::PhotonFill, seed, draw, i)
    address = Address(dx, seed, draw, (i - 1) % UInt32, domain(op))
    @inbounds out[i] = sample(op, address)
end
@inline function emit!(out, dx::MathDx.Philox4{UInt32}, op::Union{NormalFill,UniformFill}, seed, draw, i)
    raw = four_words(dx, op, seed, draw, i)
    write_four!(out, transform(op, map(unit_float, raw)), i)
end
@inline function emit!(out, dx::MathDx.Philox4{Float32}, op::NormalFill, seed, draw, i)
    offset = join_words((i - 1) % UInt32, domain(op))
    bits = MathDx.random_block(dx, seed, draw, offset)
    write_four!(out, map(x -> reinterpret(Float32, x), bits), i)
end

items(::PhotonFill, n) = n
items(::Union{UniformFill,NormalFill}, n) = cld(n, 4)
function dx_kernel!(dx, out, seed, sequence, op)
    i = Int((CUDA.blockIdx().x - 1) * CUDA.blockDim().x + CUDA.threadIdx().x)
    if i <= items(op, length(out))
        emit!(out, dx, op, seed, @inbounds(sequence[1]), i)
    end
    return nothing
end

function compile_dx(op, dx=MathDx.Philox4())
    return MathDx.plan_kernel(dx_kernel!, dx, CUDA.zeros(Float32, 4),
        SEED, CUDA.zeros(UInt64, 1), op)
end

# MathDx fixes the group size at planning time.
group_size(plan) = first(MathDx.traits(plan).threads)
direct_groups(plan::MathDx.KernelPlan) = (group_size(plan), group_size(plan))
function fill_frame!(out, plan::MathDx.KernelPlan, op, seed, rng, group=group_size(plan))
    @assert group == group_size(plan)
    B._queue_counter_draw!(B.execution_style(out), rng)
    plan(out, seed, rng.state.draw_sequence, op; blocks=cld(items(op, length(out)), group))
    return nothing
end

# Control for the default 256-thread KernelAbstractions launch.
struct Matched{E}
    engine::E
end
matched(plan::MathDx.KernelPlan) = plan
matched(engine) = Matched(engine)
function fill_frame!(out, m::Matched, op, seed, rng, group=128)
    fill_frame!(out, m.engine, op, seed, rng, group)
end

function engines_for(op, dx)
    if op isa PhotonFill
        return (; splitmix=SplitMix(), scaled=ScaledSplitMix(), philox=Philox{false}(), dx)
    elseif op isa NormalFill
        native = compile_dx(op, MathDx.Philox4{Float32}())
        return (; splitmix=SplitMix(), packed=Packed(SplitMix()), philox=Packed(Philox{false}()), dx, native)
    end
    return (; splitmix=SplitMix(), scaled=ScaledSplitMix(), packed=Packed(SplitMix()),
        philox=Packed(Philox{false}()), dx)
end

function check_engines(io, engines, op, seed)
    n = 262_147
    frame(engine, key) = prepare(CUDA.fill(NaN32, n), engine, op, key)
    pairs = map(engines) do engine
        verify!(frame(engine, seed))
    end
    @assert pairs.dx == pairs.philox
    if haskey(pairs, :scaled)
        @assert pairs.scaled == pairs.splitmix
    end
    for name in keys(engines)
        a, b = pairs[name]
        adjacent = frame(engines[name], seed + UInt64(1))
        reset!(adjacent)
        replay!(adjacent)
        check_statistics(io, name, op, seed, a, b, Array(adjacent.output))
    end
end

function check_words()
    for seed in (UInt64(0), SEED, typemax(UInt64))
        offset = seed
        subsequence = seed
        rng = MathDx.Philox(seed; subsequence, offset)
        expected = philox(words(seed), (words(offset)..., words(subsequence)...), Val(10))
        @assert Tuple(Array(rand(rng, UInt32, 4))) == expected
    end
end

function compare(directory, match_groups)
    @assert TARGET == "cuda"
    B.disable_scalar_backend!(B.CUDABackendTag)
    @show VERSION pkgversion(Random123) pkgversion(CUDA) pkgversion(MathDx) CUDA.name(CUDA.device())
    known_answers()
    check_words()
    plans = (compile_dx(UniformFill()), compile_dx(NormalFill()), compile_dx(PhotonFill(1f0)))
    cases = map(OPERATIONS) do op
        dx = op isa PhotonFill ? plans[3] : op isa NormalFill ? plans[2] : plans[1]
        engines = engines_for(op, dx)
        return match_groups ? map(matched, engines) : engines
    end
    open(joinpath(directory, "statistics.csv"), "w") do io
        println(io, "backend,engine,operation,seed,n,mean,variance,mean_z,variance_z,lag1,lag4,next_frame,next_seed,law_stat")
        for (op, engines) in zip(OPERATIONS, cases), seed in (UInt64(0), SEED)
            check_engines(io, engines, op, seed)
            println("verified ", label(op), " ", seed)
            flush(stdout)
        end
    end
    open(joinpath(directory, "timing.csv"), "w") do io
        open(joinpath(directory, "raw.csv"), "w") do raw
            println(io, "backend,width,operation,engine,median_us,p95_us,max_us,host_bytes,device_bytes,device_calls")
            println(raw, "backend,width,operation,engine,round,", join(("ns$i" for i in 1:21), ','))
            for width in (128, 352), (op, engines) in zip(OPERATIONS, cases)
                replays = map(values(engines)) do engine
                    prepare(CUDA.fill(NaN32, width^2), engine, op, SEED)
                end
                run_case(io, raw, replays, width, op, keys(engines))
            end
        end
    end
end

compare(ARGS[2], length(ARGS) == 3 && ARGS[3] == "matched")
