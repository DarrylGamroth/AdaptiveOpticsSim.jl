# Dedicated host process. These tests clear FFTW wisdom.
using Test
include("restart.jl")
include("src/session.jl")
import REVOLTReplay
include("device_history.jl")

@testset "REVOLT reference and planning records" begin
    Backends.configure_fftw_threading!(:native)
    FFTW.set_num_threads(1)
    BLAS.set_num_threads(1)
    n = 200
    key = reference_key("seed-1", n)
    @test key != reference_key("seed-2", n)
    @test key != reference_key("calibration-2", n)
    @test key != reference_key("seed-1", n - 1)
    history = [(raw=fill(UInt16(i), 2, 3), command=Float32[i], feedback=zeros(Float32, 2),
        pupil=ones(Float32, 4, 4)) for i in 1:n]
    mktempdir() do directory
        calls = Ref(0)
        generate() = (calls[] += 1; history)
        load(k=key) = cached_reference(generate, directory, k, n)
        initial = load()
        @test !initial.hit && calls[] == 1
        hit = cached_reference(() -> error("regenerated serial history"), directory, key, n)
        @test hit.hit && hit.identity == initial.identity
        @test compare_history(history, hit.hashes, n) == (0, "")
        for name in PRODUCT_NAMES
            changed = deepcopy(history)
            changed[140][name][1] += 1
            @test compare_history(changed, hit.hashes, n) == (140, string(name))
        end
        history[140].feedback[1] = -0.0f0
        @test compare_history(history, hit.hashes, n) == (140, "feedback")
        history[140].feedback[1] = 0.0f0
        @test fingerprint(:raw, history[1].raw) != fingerprint(:raw, vec(history[1].raw))
        @test fingerprint(:raw, UInt32[1]) != fingerprint(:raw, Int32[1])
        @test_throws AssertionError compare_history(history, hit.hashes, n - 1)
        plans = optimized_plans!(directory, hit)
        @test !plans.hit
        write_record(plans.path, hit.identity, [plans.generation; hit.wisdom])
        restored = optimized_plans!(directory, hit)
        @test restored.generation == plans.generation
        FFTW.plan_fft(zeros(ComplexF32, 41))
        write_record(plans.path, hit.identity, [plans.generation; export_plans(directory)])
        rewritten = optimized_plans!(directory, hit)
        @test rewritten.generation == restored.generation
        @test rewritten.snapshot != restored.snapshot
        write_record(plans.path, hit.identity, [plans.generation; zeros(UInt8, 20)])
        replacement = optimized_plans!(directory, hit)
        @test !replacement.hit && replacement.generation != plans.generation
        @test load().hit && calls[] == 1
        path = joinpath(directory, "reference.bin")
        bytes = read(path)
        for bad in (bytes[1:end-1], [bytes; 0x00], reverse(bytes))
            write(path, bad)
            @test !load().hit
            @test load().hit
        end
        # Even a well-formed serial snapshot with a valid checksum changes
        # the scientific identity when the planning data differ.
        FFTW.plan_fft(zeros(ComplexF32, 47))
        other = export_plans(directory)
        @test other != hit.wisdom
        write_record(joinpath(directory, "serial.fftw"), key, other)
        @test !load().hit
        @test load().identity != hit.identity
        write_record(joinpath(directory, "serial.fftw"), key, zeros(UInt8, 7))
        @test !load().hit
        @test !load(reference_key("seed-2", n)).hit
        @test !load(reference_key("calibration-2", n)).hit
        @test calls[] == 8
        @test_throws InterruptException cached_reference(() -> throw(InterruptException()),
            directory, "new", n)
        @test load(reference_key("calibration-2", n)).hit
        link = joinpath(directory, "link")
        symlink(path, link)
        @test_throws ErrorException read_record(link, key, n)
        @test_throws ErrorException write_record(link, key, bytes)
    end
end

@testset "A late rejection restores the serial planner before rebuilding" begin
    mktempdir() do directory
        FFTW.forget_wisdom()
        x = zeros(ComplexF64, 61)
        FFTW.plan_fft(x; flags=FFTW.ESTIMATE)
        serial = export_plans(directory)
        FFTW.forget_wisdom()
        y = zeros(ComplexF64, 101)
        FFTW.plan_fft(y; flags=FFTW.ESTIMATE)
        planned(data) = FFTW.plan_fft(data; flags=FFTW.ESTIMATE | FFTW.WISDOM_ONLY)
        @test_throws ErrorException planned(x)
        @test !isnothing(planned(y))
        function rebuild()
            @test !isnothing(planned(x))
            @test_throws ErrorException planned(y)
            return (; definition=:fresh)
        end
        serial_factory() = serial_definition(rebuild, directory, serial)
        data = (; serial_factory, attempts=Attempt[])
        plant = (; definition=:optimized)
        @test replay_definition(plant, data, :staged) === :optimized
        push!(data.attempts, Attempt(GraphCPUBudget(fftw_threads=4),
            0.0, 0, 0.0, 0.0, 140, "command"))
        @test replay_definition(plant, data, :staged) === :fresh
    end
end

@testset "Bounded, private, bitwise replay references" begin
    n = 200
    original = [(raw=fill(UInt16(i), 2, 3), command=Float32[i], feedback=zeros(Float32, 2),
        pupil=ones(Float32, 4, 4)) for i in 1:n]
    hashes = fingerprints(original)
    bytes = Base.summarysize(original)
    @test_throws ArgumentError ReplaySession(-1)
    @test isnothing(retain(original, bytes - 1))
    @test retain(original, bytes).bytes == bytes
    @test !same_product(original[1].raw, reshape(original[1].raw, 3, 2))
    @test !same_product(UInt32[0], Int32[0])
    @test_throws AssertionError compare_bytes(original, original, n - 1)
    for name in PRODUCT_NAMES
        changed = deepcopy(original)
        changed[199][name][1] += 1
        @test compare_bytes(changed, original, n) == (199, string(name))
    end
    late = deepcopy(original)
    late[end].feedback[1] = -0.0f0
    @test compare_bytes(late, original, n) == (n, "feedback")

    @testset "Device snapshots survive overwrites of the measured loop" begin
        digest = history_digest(original)
        withenv("REVOLT_DEVICE_APPLICATION" => "package",
                "REVOLT_DEVICE_REFERENCE_BYTES" => string(bytes)) do
            check = history_check(digest)
            @test verify_history!(check, late).retained == 0
            mutable_history = deepcopy(original)
            saved = verify_history!(check, mutable_history)
            @test saved == (; actual=digest, verifier=:sha256, retained=bytes)
            mutable_history[end].feedback[1] = -0.0f0
            @test verify_history!(check, mutable_history).actual != digest
            @test verify_history!(check, original) ==
                (; actual=digest, verifier=:bytes, retained=bytes)
            withenv("REVOLT_DEVICE_REFERENCE_BYTES" => string(bytes - 1)) do
                small = history_check(digest)
                @test verify_history!(small, original).retained == 0
                @test verify_history!(small, original).verifier == :sha256
            end
        end
    end

    session = ReplaySession(bytes)
    function attempt(check, history)
        i, changed = compare_history(history, check, n)
        return Attempt(GraphCPUBudget(), 0.0, 0, 0.0, 0.0, i, changed)
    end
    baseline = (; identity="seed", hashes)
    plans = (; snapshot="one")
    function successful(s, key; direct=nothing, records=hashes, final=key)
        base = (; identity="seed", hashes=records)
        return verify_replay!(s, base, (; snapshot=key), direct) do check
            trial = deepcopy(original)
            a = attempt(check, trial)
            @test iszero(a.mismatch)
            return (; snapshot=final), [a]
        end
    end
    # A fingerprint match alone cannot publish a history.
    @test_throws InterruptException verify_replay!(session, baseline, plans, nothing) do check
        @test iszero(attempt(check, deepcopy(original)).mismatch)
        @test !isnothing(check.pending)
        throw(InterruptException())
    end
    @test iszero(retained_bytes(session))
    log = diagnostics(n)
    @test_throws ArgumentError verify_replay!(session, baseline, plans, nothing) do check
        for _ in 1:2
            push!(log.attempts, attempt(check, late))
        end
        throw(ArgumentError("serial CPU replay failed validation"))
    end
    @test [a.mismatch for a in log.attempts] == [n, n]
    @test iszero(retained_bytes(session))
    @test successful(session, "one").verifier === :sha256
    @test retained_bytes(session) == bytes
    snapshot = session.reference
    @test all(!Base.mightalias(x, y) for (a, b) in zip(snapshot.history, original)
        for (x, y) in zip(a, b))
    # Poison the fingerprints. A memory hit compares bytes independently.
    @test successful(session, "one"; records=zero(hashes)).verifier === :bytes
    @test session.reference === snapshot
    @test fingerprints(snapshot.history) == hashes
    @test successful(session, "changed-plans").verifier === :sha256
    @test session.reference !== snapshot
    # The candidate and its accepted serial retry must both be discarded.
    verify_replay!(session, baseline, (; snapshot="changed-plans"), nothing) do check
        rejected = attempt(check, late)
        retry = attempt(check, deepcopy(original))
        @test rejected.mismatch == n && iszero(retry.mismatch)
        return (; snapshot="retry"), [rejected, retry]
    end
    @test iszero(retained_bytes(session))
    @test successful(session, "changed-plans").verifier === :sha256
    @test successful(session, "changed-plans"; final="rewritten").verifier === :bytes
    @test iszero(retained_bytes(session))
    @test successful(session, "rewritten").verifier === :sha256
    close(session)
    @test iszero(retained_bytes(session)) && isempty(session.identity)
    direct = retain(deepcopy(original), bytes)
    @test successful(session, "new-input"; direct).verifier === :bytes
    @test session.reference === direct
    @test_throws ArgumentError replay!(session, "", "unknown", "")
    @test iszero(retained_bytes(session))
    for limit in (0, bytes - 1)
        bounded = ReplaySession(limit)
        for _ in 1:2
            @test successful(bounded, "small").verifier === :sha256
            @test iszero(retained_bytes(bounded))
        end
    end
end

# Optional end-to-end fault injection in a private fixture. Force a serial
# decision so a late mismatch reaches the terminal failure path on any host.
if !isempty(ARGS)
    import REVOLTReplay as App
    @testset "Classic horizon, final exposure rejection and fresh replay" begin
        mktempdir() do directory
            session = App.ReplaySession(8 * 1024^2)
            n = 3
            function run!(horizon, log=App.diagnostics(n))
                return App.replay!(session, log, abspath(only(ARGS)), "revolt-classic",
                    directory; n, expected_frames=horizon, candidates=(GraphCPUBudget(),),
                    max_cores=1)
            end
            generated = run!(10n)
            @test generated.serial_frames == n && generated.verifier === :bytes
            close(session)
            reader = run!(10n)
            @test reader.result.source === :hit && reader.verifier === :sha256
            @test iszero(reader.serial_frames) && reader.retained > 0
            trace = App.diagnostics(n; trace=true)
            @test run!(10n, trace).verifier === :bytes
            @test only(trace.traces).frames == n
            @test trace.diagnostics.cache === :hit
            log = App.diagnostics(n; trace=true)
            session.reference.history[end].raw[1] ⊻= 0x0001
            @test_throws ArgumentError run!(10n, log)
            @test only(log.attempts).mismatch == n
            @test only(log.attempts).changed == "raw"
            @test log.diagnostics.rejected == GraphCPUBudget()
            @test isnothing(log.diagnostics.selected)
            @test only(log.traces).frames == n
            @test iszero(App.retained_bytes(session))
            retry = run!(10n)
            @test retry.result.source === :miss && retry.verifier === :sha256
            @test iszero(retry.serial_frames) && retry.digest == generated.digest
            @test run!(11n).result.source === :miss
            @test run!(11n).result.source === :hit
            close(session)
        end
    end
end
