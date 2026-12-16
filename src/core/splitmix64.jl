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
