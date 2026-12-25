# Private qualification of fixed, captured CUDA plants. A trial constructs
# new owners and never alters the state of a trajectory being measured.
import AdaptiveOpticsSim
include("accelerator.jl")
const CU = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)

function prepare_layout(spec, width, requested)
    Backends.with(CU._pyramid_trial_limit => width) do
        CU._build_fft_graph(() -> prepare_device_loop(spec, :whole), requested)
    end
end

function strategy_trial!(folder, name, spec, reference, cap, requested, label)
    begin_pool!()
    setup = @timed prepare_layout(spec, cap, requested)
    loop = setup.value.owner
    fence!()
    run = @timed device_frames!(loop)
    fence!()
    digest = history_digest(loop.history)
    diff = disagreement(loop.history, reference)
    @assert (digest == history_digest(reference)) == iszero(diff.mismatch)
    times = quantiles(Base.diff(loop.stamps))
    row = (; name, cap, label, digest, diff.mismatch, diff.product, peak=peak_used(),
        setup_s=setup.time, run_s=run.time, run_bytes=run.bytes, times...)
    record!(joinpath(folder, "strategies.csv"), row)
    println(row)
    flush(stdout)
    return setup.value.layouts
end

function explore_layouts(folder, name, spec, digest)
    ispath(folder) && error("supply an unused output directory")
    mkpath(folder)
    control = prepare_device_loop(spec, :whole)
    device_frames!(control)
    reference = control.history
    @assert history_digest(reference) == digest
    for cap in (32, 16, 8, 4)
        layouts = strategy_trial!(folder, name, spec, reference, cap, CU._LayoutMap(), "native")
        key = only(filter(CU._supports_packing, collect(keys(layouts))))
        println(key)
        cap == 32 || continue
        for layout in (true, CU._packed_layouts(key)...)
            proposal = copy(layouts)
            proposal[key] = layout
            strategy_trial!(folder, name, spec, reference, cap, proposal, CU._layout_name(layout))
        end
    end
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    backend, root, folder, refs = ARGS
    name, hash = last(CASES)
    explore_layouts(folder, name, inputs_for(joinpath(root, name), hash),
        read(joinpath(refs, name * ".sha256"), String))
end
