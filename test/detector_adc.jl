# Shared CPU and accelerator checks for the camera and its raw output boundary.
function emccd_adc_definition(rate, bits, full_well; noisy=false)
    detector = emccd_acquisition_node(:detector; rows=2, columns=4,
        normalized_pupil_sampling=0.05, wavelength_m=0.55e-6,
        exposure_duration_s=1, quantum_efficiency=1, gain=1,
        photon_noise=noisy, readout_noise=noisy, readout_noise_e=noisy ? 1 : 0,
        bits, full_well_e=full_well, rng_seed=1,
        photon_rate_schema="test.rate/1", frame_schema="test.frame.f32/1")
    inputs = (graph_input(:rate, :detector => :photon_rate, rate),)
    frame = graph_output(:frame, :detector => :frame)
    if bits == 14
        layout = builtin_graph_node_types().detector_frame_layout_f32(:camera, (;
            input_size=(2, 4), output_size=(2, 4), origin=(0, 0), scale=1, bias=0,
            range=(0, 16383), rounding="nearest_even", output_element_type="uint16",
            input_schema="test.frame.f32/1", output_schema="test.raw.u16/1"), (;))
        return algorithm_graph((detector, layout); inputs,
            links=(AlgorithmGraphs.link(:detector => :frame, :camera => :detector_frame),),
            outputs=(frame, graph_output(:raw, :camera => :frame)))
    end
    return algorithm_graph((detector,); inputs, outputs=(frame,))
end

function check_detector_adc(device, execution)
    rate = Float32[0 0.4 0.6 7.25; 150.5 15999 16000 17000]
    target = Backends.compute_device(device(rate))
    @testset "EMCCD digitization" begin
        for (bits, well, input, expected) in (
                (14, 16000, rate, UInt16[0 0 1 7; 154 16382 16383 16383]),
                (14, 16383, Float32[0 0.5 1.5 2.5; 3.5 16382.5 16383 16384],
                    UInt16[0 0 2 2; 4 16382 16383 16383]),
                # At full well the rounded Float32 gain gives 8388606.5.
                (23, 7, fill(7f0, 2, 4), fill(UInt32(8388607), 2, 4)),
                (nothing, nothing, rate, rate))
            definition = emccd_adc_definition(device(input), bits, well)
            graph = prepare_algorithm_graph(definition; target, execution)
            owner = AlgorithmGraphs.prepared_graph_node(graph, Val(:detector))
            readout = Detectors.output_frame(owner.prepared.detector)
            frame = graph_output(graph, Val(:frame))
            @test eltype(frame) === Float32
            @test eltype(readout) === eltype(expected)
            step_graph!(graph)
            @test Array(readout) == expected
            @test Array(frame) == expected
            if bits == 14
                raw = graph_output(graph, Val(:raw))
                @test eltype(raw) === UInt16
                @test Array(raw) == expected
            end
        end
        noisy = emccd_adc_definition(device(rate), 14, 16000; noisy=true)
        graph = prepare_algorithm_graph(noisy; target, execution)
        frame = graph_output(graph, Val(:frame))
        raw = graph_output(graph, Val(:raw))
        step_graph!(graph)
        first_codes = copy(Array(raw))
        @test Array(frame) == first_codes
        @test maximum(first_codes) <= 16383
        step_graph!(graph)
        @test Array(raw) != first_codes
        @test Array(frame) == Array(raw)
        reset_graph!(graph)
        @test all(iszero, Array(raw))
        @test all(iszero, Array(frame))
        step_graph!(graph)
        @test Array(frame) == Array(raw) == first_codes

        wide = emccd_adc_definition(device(rate), 25, 16000)
        @test_throws AlgorithmGraphError prepare_algorithm_graph(wide; target, execution)
    end
end

function check_adc_readout(device, backend)
    @testset "Frame detector ADC widths" begin
        for (T, bits, U) in ((Float32, 1, UInt8), (Float32, 9, UInt16),
                (Float32, 17, UInt32), (Float32, 25, UInt32),
                (Float64, 33, UInt64), (Float64, 63, UInt64), (Float64, 64, UInt64))
            det = Detectors.Detector(; T, backend, bits, full_well=7,
                noise=Detectors.NoiseNone())
            output = Detectors.capture!(det, device(T[0 7; 8 0]))
            upper = U((UInt128(1) << bits) - 1)
            @test eltype(output) === U
            @test Array(output) == U[0 upper; upper 0]
        end
        det = Detectors.Detector(; T=Float32, backend, bits=14, full_well=16000,
            noise=Detectors.NoiseNone())
        cube = device(reshape(Float32[0, 0.6, 7.25, 16000], 1, 2, 2))
        Detectors.capture_stack!(det, cube, similar(cube))
        @test vec(Array(cube)) == [0, 1, 7, 16383]
        wide = Detectors.Detector(; T=Float32, backend, bits=25, full_well=7,
            noise=Detectors.NoiseNone())
        fill!(cube, 7f0)
        @test_throws AdaptiveOpticsSim.InvalidConfiguration Detectors.capture_stack!(
            wide, cube, similar(cube))
        codes = similar(cube, UInt32)
        Detectors.capture_stack!(wide, codes, cube)
        @test all(==(33554431), Array(codes))
    end
end
