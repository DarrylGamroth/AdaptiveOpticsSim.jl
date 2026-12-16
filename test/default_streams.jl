function test_uniform_conversion(BackendArray)
    @testset "Seeded Float32 uniform rounding" begin
        # Probe both tie directions, the first retained bit, and both clamps.
        # Using only the top 32 bits loses the distinction just above a tie.
        words = UInt64[0, typemax(UInt64)]
        for x in (eps(Float32), 0.5f0, nextfloat(0.5f0))
            midpoint = (Float64(x) + Float64(nextfloat(x))) / 2
            tie = UInt64(ldexp(midpoint, 64))
            append!(words, (tie - 1, tie, tie + 2047, tie + 2048))
        end
        expected = map(words) do word
            u = Float32(ldexp(Float64(word >>> 11), -53))
            clamp(u, eps(Float32), prevfloat(1f0))
        end
        actual = map(BackendArray(words)) do word
            AdaptiveOpticsSim.uniform01(Float32, word)
        end
        @test Array(actual) == expected
    end
end

function test_detector_stream(backend, BackendArray)
    @testset "Standalone detector stream ($backend)" begin
        rate = BackendArray(fill(25f0, 16, 16))
        det = Detector(; T=Float32, backend)
        reference = Detector(; T=Float32, backend)
        rng = runtime_rng()
        first = Array(capture!(det, rate))
        @test first == Array(capture!(reference, rate, rng))
        # Explicit draws and an integration reset leave the default stream alone.
        capture!(det, rate, runtime_rng(42))
        reset_integration!(det)
        second = Array(capture!(det, rate))
        @test first != second
        @test second == Array(capture!(reference, rate, rng))
        @test first == Array(capture!(reference, rate))
    end
end

function test_atmosphere_stream(backend)
    @testset "Timed atmosphere stream ($backend)" begin
        tel = Telescope(; resolution=16, diameter=8, T=Float32, backend)
        model() = KolmogorovAtmosphere(tel; r0=0.2, reference_wavelength_m=5e-7, T=Float32)
        atm, reference = model(), model()
        rng = runtime_rng()
        epoch = advance_by!(atm, 1)
        advance_by!(reference, 1, rng)
        first = Array(atm.state.phase_rad)
        @test first == Array(reference.state.phase_rad)
        @test advance_by!(atm, 0) == epoch
        advance_to!(atm, 2)
        advance_to!(reference, 2, rng)
        @test first != Array(atm.state.phase_rad)
        @test Array(atm.state.phase_rad) == Array(reference.state.phase_rad)
    end
end
