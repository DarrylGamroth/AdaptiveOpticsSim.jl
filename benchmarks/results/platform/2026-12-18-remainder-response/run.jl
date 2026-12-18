# Start AMDGPU and CUDA with shared empty scratch. Once both are done,
# run CPU to verify the native samples and summarize all projections.
include("../2026-12-18-modal-leakage/setup.jl")
include("../2026-12-18-modal-leakage/split.jl")
include("../2026-12-18-modal-leakage/acquire.jl")
include("../2026-12-18-modal-leakage/project.jl")
include("acquire.jl")
include("response.jl")
include("windows.jl")
include("verify.jl")
include("piston.jl")

if backend == "amd"
    floor_tracks(reg, root, target, execution, scratch, scratch)
    compare_loop(scratch, joinpath(@__DIR__, "../2026-12-18-modal-leakage"), folder)
end
acquire(reg, caldir, scratch, backend)
wait_for(joinpath(scratch, "fit-amd.bin"))
check_injection(reg, caldir, scratch, folder, backend, "amd")
signed_replay(device, backend, scratch, folder)
if backend == "cu"
    piston_check(reg, caldir, scratch, folder, device)
end
if backend == "cpu"
    native_parity(scratch, folder)
    signed_parity(folder)
    check_remainder(scratch, joinpath(@__DIR__, "../2026-12-18-modal-leakage"), folder)
    score_windows(folder)
    summarize_response(folder)
end
