module PlacementWorkload

using PrecompileTools: @compile_workload
import AdaptiveOpticsSim.Backends as B
import CUDA

include("../../../Multirate.jl")
using .Multirate

# No device, driver context, persistent task or file is needed while building.
# Capture the common host calibration and both optical preparations. Only
# request inference for the CUDA host entry point, never execute a GPU call.
@compile_workload begin
    timing = Timing()
    calibration = Multirate.calibrate(timing, 8)
    for path in (:native, :proper)
        sim = prepare_simulation(timing; path, resolution=8)
        run_until!(sim, Multirate.ModelTimestamp(2_000_000))
        reset_simulation!(sim)
    end
    device = B.AcceleratorComputeDevice{B.CUDABackend, Int}
    kwargs = NamedTuple{(:placement, :calibration),
        Tuple{Multirate.RatePlacement, typeof(calibration)}}
    precompile(Core.kwcall, (kwargs, typeof(Multirate.prepare_loop), Timing,
        Int, Symbol, Int, device, Int))
end

end
