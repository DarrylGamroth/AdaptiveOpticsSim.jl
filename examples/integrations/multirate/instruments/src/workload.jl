# Exercise a real cached decision without timing a search in a package build.
# Precompilation workers can have only one Julia thread.
function compile_case(root, name, digest, directory)
    n = 3
    candidates = (GraphCPUBudget(),)
    spec = inputs_for(joinpath(root, name), digest)
    prepared = prepare_reference(ReplaySession(0), spec, digest, directory, n)
    (; baseline, cache, plans) = prepared
    identity = baseline.identity * bytes2hex(plans.generation)
    write_record(plans.path, baseline.identity, [plans.generation; baseline.wisdom])
    plant = load_plant(spec)
    controls = (; frames=n, max_cores=1, max_graph_bytes=2^30, warmup=5, samples=21,
        expected_frames=EXPECTED_FRAMES)
    core = AlgorithmGraphs.GraphCore
    path = core._cpu_replay_path(cache, plant.definition, candidates,
        identity, controls)
    core._write_cpu_record(path, candidates, (; budget=only(candidates), costs=()))
    session = ReplaySession(8 * 1024^2)
    for verifier in (:sha256, :bytes)
        log = diagnostics(n; trace=verifier === :bytes)
        verified = replay!(session, log, root, name, directory; n, candidates, max_cores=1)
        @assert verified.result.source === :hit && verified.verifier === verifier
        @assert iszero(verified.serial_frames)
    end
    close(session)
    return nothing
end

function compile_replay(root)
    fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
    try
        FFTW.set_num_threads(1)
        BLAS.set_num_threads(1)
        for (name, digest) in CASES
            mktempdir() do directory
                compile_case(root, name, digest, directory)
            end
        end
        precompile(replay!, (ReplaySession, String, String, String))
    finally
        FFTW.set_num_threads(fft)
        BLAS.set_num_threads(blas)
    end
    return nothing
end

# The opt-in workload compiles CPU setup, control and the typed CUDA
# preparation call. Do not create device state inside package generation.
function compile_device_hosts(root)
    target = Backends.AcceleratorComputeDevice(Backends.CUDABackend(), 0)
    for (name, digest) in CASES
        spec = inputs_for(joinpath(root, name), digest)
        precompile(prepare_device_system, (typeof(spec), typeof(target))) ||
            error("could not precompile CUDA preparation")
        precompile(prepare_captured_loop, (typeof(spec), typeof(target))) || error("could not precompile device host preparation")
        rtc = prepare_rtc(spec)
        owner = FG.prepare_scheduled_inputs(rtc.graph; buffer_depth=2)
        pixels = ones(Float32, spec.detector)
        command = zeros(Float32, 277)
        submit_pixels!(rtc, owner, command, spec, pixels, 1)
        # Exercise the same reset and snapshot types used by a prepared
        # session. No optical products or live owners survive this build.
        FG.reset!(rtc.graph)
        history = [(; raw=copy(rtc.inputs.raw), command=copy(command),
            feedback=copy(rtc.inputs[FEEDBACK]), pupil=zeros(Float32, 2, 2))]
        @assert length(history_digest(history)) == 64
        saved = deepcopy(retain(history, 1024^2))
        @assert compare_bytes(history, saved.history, 1) == (0, "")
    end
    return nothing
end
