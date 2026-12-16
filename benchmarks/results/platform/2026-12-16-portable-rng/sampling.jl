# Counter layout for Philox4x32-10. One scientific owner has a 64-bit seed.
# The counter contains a zero-based logical pixel, domain and sub-block,
# and the 64-bit draw number. Hardware coordinates never enter the address.
using Random123: philox
using KernelAbstractions: @kernel, @index, get_backend
using AdaptiveOpticsSim
const AOS = AdaptiveOpticsSim
const B = AOS.Backends

struct SplitMix end
struct Philox{PixelKey} end
struct HostStream end
struct WidePhilox end
struct ShortSplitMix end
struct ScaledSplitMix end

struct UniformFill end
struct NormalFill end
struct PhotonFill
    rate::Float32
end

domain(::UniformFill) = 0x01000000
domain(::NormalFill) = 0x02000000
domain(::PhotonFill) = 0x03000000

@inline words(x::UInt64) = (x % UInt32, (x >> 32) % UInt32)
@inline join_words(lo, hi) = UInt64(lo) | (UInt64(hi) << 32)
@inline key(::Philox{false}, seed, i) = seed
@inline key(::Philox{true}, seed, i) = AOS.splitmix64(seed ⊻ UInt64(i - 1))

struct Address{G}
    generator::G
    key::UInt64
    draw::UInt64
    pixel::UInt32
    domain::UInt32
end
Address(key, draw, pixel, tag) = Address(Philox{false}(), key, draw, pixel, tag)
@inline function block(a::Address{<:Philox}, subblock::UInt32)
    counter = (a.pixel, a.domain | subblock, words(a.draw)...)
    return philox(words(a.key), counter, Val(10))
end

@inline function sample(::SplitMix, ::UniformFill, seed, sequence, i)
    draw = B._counter_draw_key(seed, @inbounds(sequence[1]), B._RANDOM_DOMAIN_UNIFORM)
    return AOS.uniform01(Float32, B._counter_element_key(draw, i))
end
@inline sample(::SplitMix, ::NormalFill, seed, sequence, i) =
    B._counter_normal_sample(Float32, seed, sequence, i)
@inline sample(::SplitMix, op::PhotonFill, seed, sequence, i) =
    B._counter_poisson_sample(op.rate, seed, sequence, i)

@inline function sample(engine::Philox, op, seed, sequence, i)
    address = Address(key(engine, seed, i), @inbounds(sequence[1]), (i - 1) % UInt32, domain(op))
    return sample(op, address)
end
@inline function sample(::UniformFill, a::Address)
    x = block(a, 0x00000000)
    return AOS.uniform01(Float32, join_words(x[1], x[2]))
end
@inline function sample(::NormalFill, a::Address)
    x = block(a, 0x00000000)
    u = AOS.uniform01(Float32, join_words(x[1], x[2]))
    v = AOS.uniform01(Float32, join_words(x[3], x[4]))
    return sqrt(-2f0 * log(u)) * cos(Float32(2π) * v)
end

# Only a pixel's current block is live. Feed the existing AOS Poisson sampler
# four successive words per block. Reserve a separate block for the normal
# approximation, including the bounded fallback after 96 arrival draws.
mutable struct PixelDraws{Wide,A<:Address}
    address::A
    cache::NTuple{4,UInt32}
end
@inline function sample(op::PhotonFill, a::Address)
    source = PixelDraws{false,typeof(a)}(a, (0x00000000, 0x00000000, 0x00000000, 0x00000000))
    return AOS._poisson_sample(source, op.rate, Float32)
end
# Width controls for the product-of-uniforms branch. Form two UInt64
# inputs per Philox block or use only the high UInt32 of each SplitMix word.
@inline function sample(::WidePhilox, op::PhotonFill, seed, sequence, i)
    a = Address(seed, @inbounds(sequence[1]), (i - 1) % UInt32, domain(op))
    source = PixelDraws{true,typeof(a)}(a, (0x00000000, 0x00000000, 0x00000000, 0x00000000))
    return AOS._poisson_sample(source, op.rate, Float32)
end

struct ConvertedDraws{E}
    engine::E
    key::AOS._PoissonKey{Float32}
end
@inline function sample(engine::Union{ShortSplitMix,ScaledSplitMix}, op::PhotonFill, seed, sequence, i)
    draw = B._counter_draw_key(seed, @inbounds(sequence[1]), B._RANDOM_DOMAIN_POISSON)
    source = ConvertedDraws(engine, AOS._PoissonKey{Float32}(B._counter_element_key(draw, i)))
    return AOS._poisson_sample(source, op.rate, Float32)
end
@inline AOS._poisson_draw_limit(p::ConvertedDraws) = AOS._poisson_draw_limit(p.key)
@inline AOS._poisson_round(p::ConvertedDraws, x) = AOS._poisson_round(p.key, x)
@inline AOS._poisson_normal(p::ConvertedDraws) = AOS._poisson_normal(p.key)
@inline AOS._arrival_uniform(p::ConvertedDraws, d) = AOS._arrival_uniform(p.key, d)
@inline function AOS._poisson_uniform(p::ConvertedDraws, draw)
    word = AOS.splitmix64(p.key.value + UInt64(draw))
    return convert_word(p.engine, word)
end
@inline convert_word(::ShortSplitMix, word) = unit_float((word >> 32) % UInt32)

# Retain all 53 bits from the production conversion. Power-of-two scaling
# is exact on this range, including the smallest nonzero result, 2^-53.
@inline function convert_word(::ScaledSplitMix, word)
    u = Float32(word >>> 11) * Float32(0x1p-53)
    return clamp(u, eps(Float32), prevfloat(1f0))
end
@inline function sample(engine::Union{ShortSplitMix,ScaledSplitMix},
        ::UniformFill, seed, sequence, i)
    draw = B._counter_draw_key(seed, @inbounds(sequence[1]), B._RANDOM_DOMAIN_UNIFORM)
    return convert_word(engine, B._counter_element_key(draw, i))
end

@inline AOS._poisson_draw_limit(::PixelDraws) = 96
@inline AOS._poisson_round(::PixelDraws, value) = floor(value + 0.5f0)
@inline function AOS._poisson_uniform(p::PixelDraws{true}, draw)
    if isodd(draw)
        p.cache = block(p.address, ((draw - 1) >> 1) % UInt32)
        return AOS.uniform01(Float32, join_words(p.cache[1], p.cache[2]))
    end
    return AOS.uniform01(Float32, join_words(p.cache[3], p.cache[4]))
end
@inline function AOS._poisson_uniform(p::PixelDraws{false}, draw)
    lane = (draw - 1) & 3
    if lane == 0
        p.cache = block(p.address, ((draw - 1) >> 2) % UInt32)
    end
    return unit_float(@inbounds(p.cache[lane + 1]))
end
@inline function AOS._arrival_uniform(p::PixelDraws, draw)
    x = block(p.address, (draw - 1) % UInt32)
    return Float32(AOS._arrival_fraction(join_words(x[1], x[2])))
end
@inline function AOS._poisson_normal(p::PixelDraws)
    a = p.address
    return sample(NormalFill(), Address(a.generator, a.key, a.draw, a.pixel, a.domain | 0x00800000))
end

@inline unit_float(word::UInt32) =
    clamp(Float32(word) * Float32(0x1p-32), eps(Float32), prevfloat(1f0))
include("packed.jl")

@kernel function sample_kernel!(out, engine, op, seed, sequence)
    i = @index(Global, Linear)
    write_sample!(out, engine, op, seed, sequence, i)
end

# Native CPU baseline is a sequential owner, distinct from the indexed GPU path.
host_sample(::UniformFill, rng) = rand(rng, Float32)
host_sample(::NormalFill, rng) = randn(rng, Float32)
host_sample(op::PhotonFill, rng) = Float32(AOS.poisson_sample(rng, op.rate))

function fill_frame!(out::Vector, ::HostStream, op, seed, rng)
    @inbounds for i in eachindex(out)
        out[i] = host_sample(op, rng)
    end
    return nothing
end
function fill_frame!(out::Vector, engine, op, seed, sequence::Vector)
    sequence[1] += UInt64(1)
    for i in 1:work_items(engine, length(out))
        write_sample!(out, engine, op, seed, sequence, i)
    end
    return nothing
end
function fill_frame!(out, engine, op, seed, rng, group=256)
    B._queue_counter_draw!(B.execution_style(out), rng)
    sample_kernel!(get_backend(out), group)(out, engine, op, seed,
        rng.state.draw_sequence; ndrange=work_items(engine, length(out)))
    return nothing
end
