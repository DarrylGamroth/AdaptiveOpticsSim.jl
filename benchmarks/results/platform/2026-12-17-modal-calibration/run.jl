# Run after build_spiders.jl. Arguments are described in README.md.
const backend, root, scratch, out, folder = ARGS
using LinearAlgebra, Serialization
BLAS.set_num_threads(4)
if backend == "cu"
    import CUDA
    CUDA.allowscalar(false)
    device = CUDA.CuArray
    sync = CUDA.synchronize
elseif backend == "amd"
    import AMDGPU
    AMDGPU.allowscalar(false)
    device = AMDGPU.ROCArray
    sync = AMDGPU.synchronize
elseif backend == "cpu"
    device = Array
    sync = () -> nothing
else
    error("expected cpu, cu or amd")
end
include("common.jl")
include("parity.jl")
include("basis.jl")
include("optical.jl")
include("../2026-12-17-calibration-convergence/measure.jl")
include("fit.jl")
include("save.jl")
include("upstream.jl")
include("holdouts.jl")
include("validation.jl")
include("paired.jl")
include("replay.jl")
include("solvers.jl")
using TOML

function main(device, sync, backend, root, scratch, out, folder)
    target = B.compute_device(device(zeros(Float32, 1)))
    execution = backend == "cpu" ? StreamGraphExecution() : CapturedGraphExecution()
    sp = deserialize(joinpath(scratch, "sp.bin"))
    verify_bundle(device, joinpath(out, "spiders"), sp, backend)
    reg = instrument(root, target, execution)
    caldir = mkpath(joinpath(out, "cal2"))
    sizes = (28, 156, 284, 540, 1052, 1411)
    checks = (1, 28, 29, 156, 284, 540, 1052, 1411)
    frames_path = joinpath(scratch, "corrected.bin")
    if backend == "amd"
        g = IC.prepare_system(joinpath(root, "gpi2/generated/simulation.yaml");
            settings=Dict(), simulation_graph="production", target, execution).graph
        check_capture(execution, g)
        serialize(frames_path, corrected_frames(g, controller(root), reg.support, folder))
    end
    frames = deserialize(frames_path)
    basis_path = joinpath(scratch, "basis.bin")
    if backend == "amd"
        path = joinpath(root, "gpi2/calibration/artifacts/tweeter-active-to-full.fits")
        serialize(basis_path, calibrated_basis(reg, permutedims(read_image(path))))
    end
    basis = deserialize(basis_path)
    if backend == "cu"
        info = acquire_response(reg, basis, scratch)
        save_products(caldir, basis, info, scratch)
        for k in sizes
            D = load_columns(scratch, length(info.flat), k)
            make_fit(D, info.nlow, first(sizes), k, caldir)
            GC.gc()
        end
    end
    reference_cases(reg, basis, scratch, backend)
    corrected_reference(reg, frames, scratch, backend)
    if backend == "cpu"
        projection_bound(folder, basis, frames, reg.support, (0, sizes...))
        return
    end
    draws = backend == "cu" ? 8 : 4
    holdouts(reg, basis, scratch, backend, sizes; draws)
    half_checks(reg, basis, scratch, backend, checks)
    if backend == "amd"
        return
    end
    aliasing(folder, scratch, caldir, basis, sizes)
    replay_cases(reg, basis, frames[1:160], caldir, (-1, 0, 128, 256, 512, 1024, 1383),
        folder, backend)
    for b in ("cpu", "cu", "amd")
        common_challenges(folder, scratch, b, caldir, reg, basis)
        b == "cpu" && continue
        optical_errors(folder, scratch, b, (0, 28, 156, 540, 1411, "screen"))
        recovery(folder, scratch, b, caldir, basis, sizes)
        derivative_errors(folder, scratch, b, load_columns(scratch, 115712, 1411),
            50176, checks)
        for n in (156, 284, 540)
            paired_trial(folder, scratch, n, (1, 10, 100, 1000), b; trials=8)
        end
    end
end

if get(ENV, "STUDY_STAGE", "images") == "images"
    main(device, sync, backend, root, scratch, out, folder)
else
    sizes = (28, 156, 284, 540, 1052, 1411)
    caldir = joinpath(out, "cal2")
    if backend == "amd"
        target = B.compute_device(device(zeros(Float32, 1)))
        reg = instrument(root, target, CapturedGraphExecution())
        frames = deserialize(joinpath(scratch, "corrected.bin"))
        basis = deserialize(joinpath(scratch, "basis.bin"))
        replay_cases(reg, basis, frames[1:60], caldir, (128,), folder, backend)
    end
    map_errors(device, folder, scratch, backend, caldir, sizes)
    solver_study(device, sync, folder, backend, deserialize(joinpath(scratch, "sp.bin")),
        scratch, caldir, (28, 156, 540, 1411))
end
