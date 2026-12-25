@testset "Local placement decisions and verified recovery" begin
    mktempdir() do folder
        path = joinpath(folder, "choice")
        allowed = ("device", "event")
        key = decision_key(:cuda, 1, (128, 128))
        digest = decision_key(:trajectory)
        good = PlacementDecision("event", digest, 10.0, 12.0, 20, 100)
        read_choice() = load_decision(path, key, allowed)
        @test isnothing(read_choice())
        save_decision(path, key, good)
        @test read_choice() == good
        @test isnothing(load_decision(path, decision_key(:cuda, 2, (128, 128)), allowed))
        @test isnothing(load_decision(path, key, ("device",)))
        @test isnothing(load_decision(path, key, allowed, 19))
        @test_throws ArgumentError save_decision(path, key,
            PlacementDecision("event", digest, NaN, 12.0, 20, 100))
        @test read_choice() == good
        bytes = read(path)
        for damaged in (bytes[1:end-1], [bytes; 0xff], zeros(UInt8, RECORD_LIMIT + 1),
                replace(String(copy(bytes)), "event" => "device"))
            write(path, damaged)
            @test isnothing(read_choice())
        end
        save_decision(path, key, good)
        calls = String[]
        run(s) = (push!(calls, s); (; peak=1, digest=s == "event" ? "bad" : digest))
        output, retry = verified_replay(run, path, "event", "device", digest)
        @test output.digest == digest && retry
        @test calls == ["event", "device"] && isnothing(read_choice())
        reference = joinpath(folder, "reference")
        write_reference(reference, key, digest)
        @test read_reference(reference, key) == digest
        @test isnothing(read_reference(reference, "other"))
        @test_throws ErrorException verify_reuse(() -> error("reset"), path, key, good)
        @test isnothing(read_choice())
        verify_reuse(() -> nothing, path, key, good)
        @test read_choice() == good
        @test_throws ErrorException verify_reuse(() -> error("reset"), path, key, nothing)
        @test isnothing(read_choice()) && read_reference(reference, key) == digest
        write(reference, zeros(UInt8, 65))
        @test isnothing(read_reference(reference, key))
        save_decision(path, key, good)
        result, retry = verified_replay(path, "event", "device", digest) do s
            (; peak=s == "device" ? 1 : DEVICE_LIMIT + 1, digest)
        end
        @test retry && result.peak == 1 && isnothing(read_choice())
        @test_throws ErrorException verified_replay(run, path, "device", "device", "bad")
        @test_throws ErrorException verified_replay(
            _ -> (; peak=DEVICE_LIMIT + 1, digest), path, "device", "device", digest)
    end
end
