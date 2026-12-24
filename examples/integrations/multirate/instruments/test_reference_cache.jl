# Dedicated host process. These tests clear FFTW wisdom.
include("restart.jl")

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
        @test optimized_plans!(directory, hit).generation == plans.generation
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
