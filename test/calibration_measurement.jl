function test_calibration_measurement(selector)
    @testset "Calibration measurement lifetime ($selector)" begin
        tel = Telescope(; resolution=8, diameter=8.0, T=Float32, backend=selector)
        pupil = PupilFunction(tel; T=Float32, backend=selector)
        dm = DeformableMirror(tel; n_act=2, influence_width=0.4f0, T=Float32,
            backend=selector)
        buffer = fill!(similar(pupil.opd, 64), -2f0)
        measurement = WFSMeasurement(buffer; units=:metre, kind=:phase)
        measure! = (product, input) -> copyto!(measurement_storage(product), vec(input.opd))
        result = interaction_matrix(dm, measurement, pupil; amplitude=0.125f0) do product, input
            @test measurement_storage(product) === buffer
            measure!(product, input)
        end
        @test any(!iszero, Array(result.matrix))
        @test all(==(-2f0), Array(buffer))

        fail! = (product, input) -> begin
            fill!(measurement_storage(product), 99f0)
            error("failed measurement")
        end
        @test_throws ErrorException interaction_matrix(fail!, dm, measurement, pupil)
        @test all(==(-2f0), Array(buffer))
        @test all(iszero, Array(pupil.opd))

        out = similar(result.matrix)
        stored = Calibration.interaction_matrix!(measure!, out, dm, measurement, pupil;
            amplitude=0.125f0)
        @test stored.matrix === out
        @test Array(out) ≈ Array(result.matrix)
        @test Array(buffer) == Array(out)[:, end]
    end
end
