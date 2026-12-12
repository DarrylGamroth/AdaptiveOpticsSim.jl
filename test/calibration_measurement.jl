function test_calibration_measurement(selector)
    @testset "Calibration measurement lifetime ($selector)" begin
        tel = Telescope(; resolution=8, diameter=8.0, T=Float32, backend=selector)
        pupil = PupilFunction(tel; T=Float32, backend=selector)
        dm = DeformableMirror(tel; n_act=2, influence_width=0.4f0, T=Float32,
            backend=selector)
        buffer = fill!(similar(pupil.opd, 64), -2f0)
        measurement = WFSMeasurement(buffer; units=:metre, kind=:phase)
        measure! = (product, input) -> copyto!(measurement_storage(product), vec(input.opd))
        result = interaction_matrix(dm, measurement, pupil, measure!; amplitude=0.125f0)
        @test any(!iszero, Array(result.matrix))
        @test all(==(-2f0), Array(buffer))

        fail! = (product, input) -> begin
            fill!(measurement_storage(product), 99f0)
            error("failed measurement")
        end
        @test_throws ErrorException interaction_matrix(dm, measurement, pupil, fail!)
        @test all(==(-2f0), Array(buffer))
        @test all(iszero, Array(pupil.opd))

        out = similar(result.matrix)
        stored = Calibration.interaction_matrix!(out, dm, measurement, pupil, measure!;
            amplitude=0.125f0)
        @test stored.matrix === out
        @test Array(out) ≈ Array(result.matrix)
        @test Array(buffer) == Array(out)[:, end]
    end
end
