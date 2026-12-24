"""
    Atmospheres

Canonical owner of atmospheric models and evolving state, source-direction
geometry, prepared directional rendering, and atmosphere-coupled propagation.
"""
module Atmospheres

using FixedSizeArrays: FixedSizeVector, FixedSizeVectorDefault
using KernelAbstractions
using LinearAlgebra
using Random
using SpecialFunctions
using Statistics

import ..AdaptiveOpticsSim:
    AbstractAdaptiveOpticsSimError,
    DimensionMismatchError,
    FastProfile,
    AbstractFidelityProfile,
    InvalidConfiguration,
    NumericalConditionError,
    ScientificProfile,
    SplitMix64RNG,
    UnsupportedAlgorithm,
    _fixed_size_union_vector,
    _scaled_kv56_scalar,
    default_fidelity_profile,
    fftfreq!,
    runtime_rng

import ..Backends:
    AbstractArrayBackend,
    AbstractComputeDevice,
    AcceleratorStyle,
    CPUBackend,
    AbstractExecutionStyle,
    KernelLaunchPhase,
    ScalarCPUStyle,
    _throw_compute_device_error,
    _with_compute_device,
    _resolve_array_backend,
    _resolve_backend_selector,
    allocate_device_array,
    backend,
    begin_kernel_phase,
    compute_device,
    compute_device_backend,
    execute_fft_plan!,
    execution_style,
    finish_kernel_phase!,
    launch_kernel!,
    launch_kernel_async!,
    _plan_workspace_fft!,
    plan_fft_backend!,
    plan_ifft_backend!,
    queue_kernel!,
    randn_backend!,
    require_same_backend,
    synchronize_backend!

import ..Optics:
    AbstractOpticalElement,
    AbstractSource,
    AchromaticSpectralCoordinate,
    Asterism,
    ElectricField,
    ExtendedSource,
    _complex_hadamard_async!,
    _enqueue_fresnel!,
    _prepare_fresnel_fft,
    _prepare_fresnel_transfer,
    MetricCoordinates,
    NonCombinableProduct,
    OpticalPlaneMetadata,
    PointSampledMeasure,
    PupilFieldFormationPlan,
    PupilFunction,
    PupilPlane,
    SpectralSource,
    Telescope,
    UnspecifiedNormalization,
    _accumulate_field_intensity_async!,
    _converted_nonnegative_finite,
    _converted_positive_finite,
    _converted_finite,
    apply_phase_async!,
    coordinates_xy_arcsec,
    extended_source_asterism,
    fill_electric_field_async!,
    freeze_source,
    intensity_async!,
    plane_metadata,
    prepare_pupil_field,
    propagate!,
    pupil_mask,
    pupil_reflectivity,
    require_leaf_source,
    require_same_plane_grid,
    source_height_m,
    source_radiometric_value,
    source_with_wavelength_and_radiometric_value,
    spectral_bundle,
    validate_plane_storage,
    wavelength

"""Invalid or non-monotonic explicit atmosphere model time."""
struct AtmosphereTimeError <: AbstractAdaptiveOpticsSimError
    msg::String
end

"""Missing, stale, or incompatible atmosphere epoch identity."""
struct AtmosphereEpochError <: AbstractAdaptiveOpticsSimError
    msg::String
end

"""Base type for atmospheric models."""
abstract type AbstractAtmosphere <: AbstractOpticalElement end

"""
Atmospheres whose shared evolution is advanced with explicit model time and
published as immutable current-state epoch identity tokens.
"""
abstract type AbstractTimedAtmosphere <: AbstractAtmosphere end

"""
Configuration-only declaration of one maintained explicitly timed atmosphere.

Concrete definitions own scientific parameters and stable layer identities,
but no numerical arrays, backend/device selection, mutable evolution state,
plans, workspace, or RNG streams.
"""
abstract type AbstractTimedAtmosphereDefinition end

# Extension seam retained for untimed/static test atmospheres and user models.
# Maintained stochastic atmospheres use `advance_by!` / `advance_to!` instead.
"""
Atmosphere extension point. For built-in timed atmospheres, call `advance_by!` with an
interval or `advance_to!` with an absolute time and render at the returned epoch.
"""
function advance! end

include("source_geometry.jl")
include("kolmogorov.jl")
include("infinite_screen_math.jl")
include("infinite_screen.jl")
include("multilayer.jl")
include("spatial_ao_residual.jl")
include("definitions.jl")
include("direction_batch.jl")
include("phase_stats.jl")
include("layered_fresnel.jl")
include("atmospheric_field_propagation.jl")
include("api.jl")

end # module Atmospheres
