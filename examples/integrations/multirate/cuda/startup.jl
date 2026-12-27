# Standalone diagnostics only. Use --trace-compile on this process, then
# launch the benchmark driver in a different process with no tracing.
const IMPORT_START = time()
using CUDA
const CUDA_IMPORT = time() - IMPORT_START
const CONTEXT = @timed begin
    CUDA.functional() || error("CUDA unavailable")
    CUDA.allowscalar(false)
    CUDA.synchronize()
end
include("../instruments/cuda_reuse.jl")

function setup_probe(folder, spec, name, digest, strategy, attempt)
    build = @timed begin
        loop = build_loop(spec, strategy)
        fence!()
    end
    run = @timed begin
        device_frames!(loop)
        fence!()
    end
    @assert history_digest(loop.history) == digest
    reset = @timed begin
        replay = reset_loop(loop)
        fence!()
    end
    device_frames!(replay)
    fence!()
    @assert history_digest(replay.history) == digest
    row = (; name, strategy, attempt, setup_s=build.time, compile_s=build.compile_time,
        recompile_s=build.recompile_time, setup_gc_s=build.gctime, run_s=run.time,
        run_compile_s=run.compile_time, reset_s=reset.time, digest)
    record!(joinpath(folder, "startup.csv"), row)
    println(row)
    flush(stdout)
end

function fft_probe(folder, attempt)
    stack = CUDA.zeros(ComplexF32, 1024, 1024, 32)
    fence!()
    create = @timed begin
        forward = CU._pyramid_plan(Backends.plan_repeated_fft_backend!(stack, (1, 2)))
        backward = CU._pyramid_plan(Backends.plan_repeated_bfft_backend!(stack, (1, 2)))
        fence!()
    end
    spec = CU._pyramid_precision(ComplexF32)
    source = CU._pyramid_mask_source(1024)
    ir = @timed CU._pyramid_callback_ir(spec.header * source, CUDA.capability(CUDA.device()))
    @assert !isnothing(ir.value)
    callbacks = @timed begin
        store = CU._pyramid_callback(forward, spec, similar(stack, 1024, 1024), source,
            "pyramid_store", spec.store, Cint[1024, 1024], 32)
        intensity = CU._pyramid_intensity_store(stack, backward)
        @assert !isnothing(store) && !isnothing(intensity)
        fence!()
    end
    record!(joinpath(folder, "fft.csv"), (; attempt, plans_s=create.time,
        mask_ir_s=ir.time, linked_plans_s=callbacks.time))
end

function diagnose(args)
    _, root, folder, refs = args
    ispath(folder) && error("use an unused output directory")
    mkpath(folder)
    record!(joinpath(folder, "init.csv"), (; cuda_import_s=CUDA_IMPORT,
        context_s=CONTEXT.time, context_compile_s=CONTEXT.compile_time))
    for (name, hash) in reverse(CASES)
        spec = inputs_for(joinpath(root, name), hash)
        digest = read(joinpath(refs, name * ".sha256"), String)
        strategy = "intensity" in loop_strategies(spec) ? "intensity" : "whole"
        for attempt in 1:2
            begin_pool!()
            setup_probe(folder, spec, name, digest, strategy, attempt)
        end
    end
    begin_pool!()
    for i in 1:3
        fft_probe(folder, i)
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && diagnose(ARGS)
