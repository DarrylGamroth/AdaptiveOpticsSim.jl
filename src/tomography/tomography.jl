"""
    Tomography

Canonical owner of guide-star geometry, atmospheric tomography models,
tomographic reconstruction, fitting, and DM-command projection.
"""
module Tomography

import AdaptiveOpticsCalibration

using KernelAbstractions
using LinearAlgebra
using SparseArrays

import ..AdaptiveOpticsSim:
    DimensionMismatchError,
    InvalidConfiguration,
    UnsupportedAlgorithm

import ..Backends:
    AcceleratorStyle,
    ScalarCPUStyle,
    backend_symmetric_product,
    execution_style,
    compute_device,
    launch_kernel!,
    launch_kernel_async!

import ..Optics:
    DeformableMirror

import ..Detectors:
    Detector,
    readout_noise

import ..WavefrontSensors:
    n_valid_subapertures

import ..Calibration:
    AbstractBuildBackend,
    CPUBuildBackend,
    GPUArrayBuildBackend,
    InteractionMatrix,
    NativeBuildBackend,
    _backend_array,
    default_build_backend,
    materialize_build

include("parameters.jl")
include("geometry.jl")
include("fitting.jl")
include("reconstructors.jl")
include("iterative.jl")
include("command_action.jl")
include("api.jl")

end # module Tomography
