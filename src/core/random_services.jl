const _SPLITMIX64_INCREMENT = UInt64(0x9e3779b97f4a7c15)

@inline function splitmix64(x::UInt64)
    z = x + _SPLITMIX64_INCREMENT
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

@noinline function _invalid_splitmix64_seed(seed::Integer)
    throw(InvalidConfiguration(
        "SplitMix64 seeds must be integers from 0 through $(typemax(UInt64)); got $seed",
    ))
end

@inline function _splitmix64_seed(seed::Integer)
    seed isa Bool && _invalid_splitmix64_seed(seed)
    (seed < 0 || seed > typemax(UInt64)) && _invalid_splitmix64_seed(seed)
    return UInt64(seed)
end

"""
    SplitMix64RNG(seed=0)

Explicit state owner for the package's host-side SplitMix64 random stream.
Retain one instance per simulation concern and mutate it from one execution
owner. The generator is deterministic for a fixed seed and does not depend on
Julia's task-local default RNG.
Equality and hashing use the current state. Do not advance or reseed a
generator while it is a dictionary key or a set member.
"""
mutable struct SplitMix64RNG <: AbstractRNG
    state::UInt64

    SplitMix64RNG(seed::Integer=0) = new(_splitmix64_seed(seed))
end

function Random.seed!(rng::SplitMix64RNG, seed::Integer)
    rng.state = _splitmix64_seed(seed)
    return rng
end

Base.copy(rng::SplitMix64RNG) = SplitMix64RNG(rng.state)

function Base.copy!(destination::SplitMix64RNG, source::SplitMix64RNG)
    destination.state = source.state
    return destination
end

Base.:(==)(left::SplitMix64RNG, right::SplitMix64RNG) =
    left.state == right.state
Base.hash(rng::SplitMix64RNG, seed::UInt) =
    hash(rng.state, hash(SplitMix64RNG, seed))

function Base.show(io::IO, rng::SplitMix64RNG)
    print(io, "SplitMix64RNG(state=0x", string(rng.state; base=16, pad=16), ")")
end

@inline function Random.rand(
    rng::SplitMix64RNG,
    ::Random.SamplerType{UInt64},
)
    value = splitmix64(rng.state)
    rng.state += _SPLITMIX64_INCREMENT
    return value
end

for T in (Bool, Base.BitInteger64_types...)
    T === UInt64 && continue
    @eval @inline Random.rand(
        rng::SplitMix64RNG,
        ::Random.SamplerType{$T},
    ) = rand(rng, UInt64) % $T
end

@inline Random.rand(
    rng::SplitMix64RNG,
    ::Random.SamplerType{UInt128},
) = rand(rng, UInt64) | ((rand(rng, UInt64) % UInt128) << 64)

@inline Random.rand(
    rng::SplitMix64RNG,
    ::Random.SamplerType{Int128},
) = rand(rng, UInt128) % Int128

Random.rng_native_52(::SplitMix64RNG) = UInt64

"""
    runtime_rng(seed=0)

Return a `SplitMix64RNG` for new runtime, benchmark, and RTC/HIL simulations.
The stream is stable for a fixed seed across CPU and host-driven accelerator
execution. Retain the returned object as explicit single-writer state.
"""
runtime_rng(seed::Integer=0) = SplitMix64RNG(seed)

"""
    deterministic_reference_rng(seed=0)

Return the preferred RNG for reference data, regression fixtures, and examples
where preserving the historical stream matters.
"""
deterministic_reference_rng(seed::Integer=0) = MersenneTwister(seed)

@inline function uniform01(::Type{T}, x::UInt64) where {T<:AbstractFloat}
    u = T(ldexp(Float64(x >>> 11), -53))
    return clamp(u, eps(T), prevfloat(one(T)))
end

@inline function normal01(::Type{T}, x1::UInt64, x2::UInt64) where {T<:AbstractFloat}
    u1 = uniform01(T, splitmix64(x1))
    u2 = uniform01(T, splitmix64(x2))
    radius = sqrt(T(-2) * log(u1))
    phase = T(2 * pi) * u2
    return radius * cos(phase)
end

# A per-pixel key addresses sub-draws without mutating the graph's draw counter.
struct _PoissonKey{T<:AbstractFloat}
    value::UInt64
end

const _POISSON_NORMAL_APPROXIMATION_MEAN = 30
# Bound device work even for an unusually long sequence of arrivals.
_poisson_draw_limit(::_PoissonKey) = 96
_poisson_draw_limit(::AbstractRNG) = typemax(Int)

@inline _poisson_uniform(rng::AbstractRNG, draw) = rand(rng)
@inline _poisson_uniform(key::_PoissonKey{T}, draw) where {T} =
    uniform01(T, splitmix64(key.value + UInt64(draw)))

# Preserve the existing stream, precision and rounding convention of each source.
@inline _poisson_normal(rng::AbstractRNG) = randn(rng)
@inline _poisson_normal(key::_PoissonKey{T}) where {T} =
    normal01(T, key.value + _SPLITMIX64_INCREMENT, key.value + 2 * _SPLITMIX64_INCREMENT)
@inline _poisson_round(::AbstractRNG, value) = round(Int, value)
@inline _poisson_round(::_PoissonKey{T}, value) where {T} = floor(value + T(0.5))

# Tiny probabilities need the low tail below the clamp used for log(U).
# Use all 64 bits of the SplitMix word with the same draw advancement.
@inline _arrival_fraction(word::UInt64) = ldexp(Float64(word), -64)
@inline _arrival_uniform(rng::AbstractRNG, draw) = rand(rng)
@inline _arrival_uniform(rng::SplitMix64RNG, draw) = _arrival_fraction(rand(rng, UInt64))
@inline _arrival_uniform(key::_PoissonKey{T}, draw) where {T} =
    T(_arrival_fraction(splitmix64(key.value + UInt64(draw))))

@inline poisson_sample(rng::AbstractRNG, λ::Real) = _poisson_sample(rng, float(λ), Int)
@inline poisson_sample(key::_PoissonKey{T}, λ::T) where {T} = _poisson_sample(key, λ, T)

# Float16 exp(-λ) rounds to zero by λ = 18, before the switch to the
# normal approximation at 30. Widen both the threshold and the keyed draws.
@inline poisson_sample(rng::AbstractRNG, λ::Float16) = poisson_sample(rng, Float32(λ))
@inline poisson_sample(key::_PoissonKey{Float16}, λ::Float16) =
    Float16(poisson_sample(_PoissonKey{Float32}(key.value), Float32(λ)))

@inline function _poisson_sample(source, λ, ::Type{R}) where {R}
    λ <= zero(λ) && return zero(R)
    if λ < _POISSON_NORMAL_APPROXIMATION_MEAN
        if λ <= eps(one(λ))
            # Compare 1 − ∏(1 − Uᵢ) with 1 − exp(−λ) without subtracting
            # nearly equal numbers. Here exp(−λ) can round to one.
            probability = -expm1(-λ)
            cumulative = zero(λ)
            for draw in 1:_poisson_draw_limit(source)
                u = _arrival_uniform(source, draw)
                cumulative += (1 - cumulative) * u
                cumulative >= probability && return R(draw - 1)
            end
        else
            limit = exp(-λ)
            product = one(λ)
            for draw in 1:_poisson_draw_limit(source)
                product *= _poisson_uniform(source, draw)
                product <= limit && return R(draw - 1)
            end
        end
    end
    # High rates and the bounded device fallback use the same normal approximation.
    value = λ + sqrt(λ) * _poisson_normal(source)
    return max(zero(R), _poisson_round(source, value))
end
