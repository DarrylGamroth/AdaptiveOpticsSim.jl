"""
    Backends

Canonical owner of array-backend selectors, compute-device identity, and
backend extension protocols. Scientific and optical kernels remain with the
domains that define their physical meaning.
"""
module Backends

using AbstractFFTs
using Base.ScopedValues: ScopedValue, with
import FFTW
using FixedSizeArrays: FixedSizeArray, FixedSizeArrayDefault, FixedSizeVector
using KernelAbstractions
using LinearAlgebra
using Random

import ..AdaptiveOpticsSim:
    AbstractAdaptiveOpticsSimError,
    DimensionMismatchError,
    InvalidConfiguration,
    _PoissonKey,
    _SPLITMIX64_INCREMENT,
    normal01,
    poisson_sample,
    runtime_rng,
    splitmix64,
    uniform01

include("fftw_threading.jl")
include("arrays.jl")
include("fft_transpose.jl")
include("output_snapshot.jl")
include("reductions.jl")
include("random.jl")
include("api.jl")

end # module Backends
