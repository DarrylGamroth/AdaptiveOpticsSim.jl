"""
Model adaptive-optics plants with explicit physical products and prepared execution.
Use `Optics`, `Atmospheres`, `WavefrontSensors` and `Detectors` directly or compose
complete frames with `AlgorithmGraphs`. The simulator leaves transport, wall-clock
pacing and operational control to the application.
"""
module AdaptiveOpticsSim

__precompile__(true)

using AbstractFFTs
import AdaptiveOpticsCalibration
import FFTW
using FixedSizeArrays: FixedSizeVectorDefault
using KernelAbstractions
using LinearAlgebra
using Logging
using Random
using SparseArrays
using SpecialFunctions
using Statistics

"""
AdaptiveOpticsSim.jl

Julia adaptive optics simulation toolkit (in development).
"""
const PROJECT_STATUS = :in_development

include("core/errors.jl")
include("core/profiles.jl")
include("core/splitmix64.jl")
include("core/random_services.jl")
include("backends/backends.jl")
include("core/utils.jl")

# Configuration serialization remains a root-owned cross-domain seam. Declare
# its generic before domain modules add methods, then install the shared
# fallbacks after the first physical owner has loaded.
function config_value end

include("optics/optics.jl")
include("core/types.jl")
include("core/config.jl")
include("core/kv56.jl")
include("core/timing.jl")

include("atmosphere/atmospheres.jl")
include("detectors/detectors.jl")
include("wfs/wavefront_sensors.jl")
include("calibration/calibration.jl")
include("tomography/tomography.jl")
include("algorithm_graphs/algorithm_graphs.jl")

include("simulations/simulations.jl")

include("exports.jl")

end # module AdaptiveOpticsSim
