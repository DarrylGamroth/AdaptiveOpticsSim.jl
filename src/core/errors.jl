"""Base exception type for AdaptiveOpticsSim.jl."""
abstract type AbstractAdaptiveOpticsSimError <: Exception end

"""A parameter or combination of options violates a model or execution requirement."""
struct InvalidConfiguration <: AbstractAdaptiveOpticsSimError
    msg::String
end

"""The supplied arrays or physical grids have incompatible dimensions."""
struct DimensionMismatchError <: AbstractAdaptiveOpticsSimError
    msg::String
end

"""The requested combination of model, operation or backend is unavailable."""
struct UnsupportedAlgorithm <: AbstractAdaptiveOpticsSimError
    msg::String
end

"""The requested calculation cannot proceed with the supplied numerical conditions."""
struct NumericalConditionError <: AbstractAdaptiveOpticsSimError
    msg::String
end

Base.showerror(io::IO, e::AbstractAdaptiveOpticsSimError) = print(io, e.msg)
