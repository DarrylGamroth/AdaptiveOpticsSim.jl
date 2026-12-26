module REVOLTReplay

using PrecompileTools: @compile_workload
using Preferences: @load_preference

include("loop.jl")
include("policies.jl")
include("../reference_cache.jl")
include("staged.jl")
include("session.jl")
include("device.jl")

# No checkout is needed for an ordinary package build. The application owner
# can opt in to a local CPU build against the two pinned instrument fixtures.
include("workload.jl")
const WORKLOAD_ENABLED = !isempty(@load_preference("workload_root", ""))
const DEVICE_ROOT = @load_preference("device_workload_root", "")
@compile_workload begin
    isempty(DEVICE_ROOT) || compile_device_hosts(DEVICE_ROOT)
    WORKLOAD_ENABLED && compile_replay(@load_preference("workload_root"))
end

end
