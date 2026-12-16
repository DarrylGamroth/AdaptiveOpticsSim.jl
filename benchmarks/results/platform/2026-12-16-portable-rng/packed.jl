# Compare the same four-sample layout and transform for both generators.
# The last partial block never writes beyond the end of the output.
struct Packed{E}
    engine::E
end
work_items(engine, n) = n
work_items(::Packed, n) = cld(n, 4)

@inline function four_words(::SplitMix, op, seed, draw, i)
    tag = op isa UniformFill ? B._RANDOM_DOMAIN_UNIFORM : B._RANDOM_DOMAIN_NORMAL
    key = B._counter_draw_key(seed, draw, tag)
    return (words(B._counter_element_key(key, 2i-1))...,
            words(B._counter_element_key(key, 2i))...)
end
@inline function four_words(::Philox, op, seed, draw, i)
    return block(Address(seed, draw, (i-1) % UInt32, domain(op)), 0x00000000)
end
@inline function normal_pair(u, v)
    r = sqrt(-2f0 * log(u))
    s, c = sincos(Float32(2π) * v)
    return r * c, r * s
end
@inline transform(::UniformFill, u) = u
@inline transform(::NormalFill, u) =
    (normal_pair(u[1], u[2])..., normal_pair(u[3], u[4])...)

@inline function write_sample!(out, engine, op, seed, sequence, i)
    @inbounds out[i] = sample(engine, op, seed, sequence, i)
    return nothing
end
@inline function write_sample!(out, engine::Packed, op, seed, sequence, i)
    raw = four_words(engine.engine, op, seed, @inbounds(sequence[1]), i)
    values = transform(op, map(unit_float, raw))
    return write_four!(out, values, i)
end
@inline function write_four!(out, values, i)
    for j in 1:4
        index = 4 * (i-1) + j
        if index <= length(out)
            @inbounds out[index] = values[j]
        end
    end
    return nothing
end
