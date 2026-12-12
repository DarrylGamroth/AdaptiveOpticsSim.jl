"""Base exception type for AdaptiveOpticsSim.jl."""
abstract type AbstractAdaptiveOpticsSimError <: Exception end

struct InvalidConfiguration <: AbstractAdaptiveOpticsSimError
    msg::String
end

struct DimensionMismatchError <: AbstractAdaptiveOpticsSimError
    msg::String
end

struct UnsupportedAlgorithm <: AbstractAdaptiveOpticsSimError
    msg::String
end

struct NumericalConditionError <: AbstractAdaptiveOpticsSimError
    msg::String
end

Base.showerror(io::IO, e::AbstractAdaptiveOpticsSimError) = print(io, e.msg)
