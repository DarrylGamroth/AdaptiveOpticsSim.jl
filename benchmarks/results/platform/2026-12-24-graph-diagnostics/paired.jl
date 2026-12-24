# Local, same-host control for the 5.8 vs 5.9 experiment. Use the respective
# instrument projects and a new, trusted directory with one writer.
import REVOLTReplay as App

function paired(mode, root, experiment, name)
    core = App.AlgorithmGraphs.GraphCore
    digest = last(only(filter(c -> first(c) == name, App.CASES)))
    n = App.FRAMES
    spec = App.inputs_for(abspath(root, name), digest)
    source = joinpath(experiment, "plans", name)
    budget = App.GraphCPUBudget(; fftw_threads=4)
    controls = (; frames=n, max_cores=4, max_graph_bytes=2^30, warmup=5,
        samples=21, expected_frames=App.EXPECTED_FRAMES)
    if mode == "collect"
        directory = joinpath(experiment, "p58", name)
        @assert isfile(joinpath(directory, "reference.bin")) && !ispath(source)
        staged = App.prepare_reference(App.ReplaySession(0), spec, digest, directory, n)
        (; baseline, plans, cache) = staged
        @assert baseline.hit && plans.hit
        plant = App.load_plant(spec)
        identity = baseline.identity * bytes2hex(plans.generation)
        path = core._cpu_replay_path(cache, plant.definition, App.CANDIDATES, identity, controls)
        old = core._read_cpu_record(path, App.CANDIDATES, length(plant.definition.nodes))
        @assert old.budget == budget && isempty(old.costs)
        data = App.read_record(plans.path, baseline.identity, App.HASH_BYTES + App.MAX_PLAN_BYTES)
        mkpath(source; mode=0o700)
        write(joinpath(source, "serial"), baseline.wisdom)
        write(joinpath(source, "optimized"), data[App.HASH_BYTES + 1:end])
        write(joinpath(source, "digest"), baseline.digest)
    elseif mode == "verify"
        # Generate all products on the new source. Only planning inputs cross
        # the boundary. Require the same digest and a full scheduled check
        # before storing the fixed comparison budget under its own key.
        directory = joinpath(experiment, "matched", name)
        @assert !ispath(directory)
        mkpath(directory; mode=0o700)
        App.write_record(joinpath(directory, "serial.fftw"), App.reference_key(digest, n),
            read(joinpath(source, "serial")))
        staged = App.prepare_reference(App.ReplaySession(0), spec, digest, directory, n)
        (; baseline, plans, cache) = staged
        @assert !baseline.hit && !plans.hit
        @assert baseline.digest == read(joinpath(source, "digest"), String)
        wisdom = read(joinpath(source, "optimized"))
        @assert App.restore_plans!(cache, wisdom)
        plant = App.load_plant(spec)
        log = App.diagnostics(n)
        trial = (; spec, n, plant.port, history=nothing, expected=baseline.hashes,
            log.stamps, log.attempts)
        decision = (; budget, costs=())
        valid = core._replay_decision(() -> deepcopy(plant.definition), plant.definition,
                decision, n, controls.max_graph_bytes, 0) do graph, b
            App.attempt!(trial, graph, b)
        end
        @assert valid && iszero(only(log.attempts).mismatch)
        identity = baseline.identity * bytes2hex(plans.generation)
        path = core._cpu_replay_path(cache, plant.definition, App.CANDIDATES, identity, controls)
        App.write_record(plans.path, baseline.identity, [plans.generation; wisdom])
        core._write_cpu_record(path, App.CANDIDATES, decision)
    else
        error("use collect on 5.8 or verify on 5.9")
    end
    println(mode, " ", name, " ", baseline.digest)
end

App.Backends.configure_fftw_threading!(:native)
App.FFTW.set_num_threads(1)
App.BLAS.set_num_threads(1)
paired(ARGS...)
