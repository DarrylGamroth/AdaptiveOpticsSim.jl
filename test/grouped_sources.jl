# Keep one unused plane to catch reducing capacity instead of the active count.
function grouped_test_render!(dest, image, weight)
    @. dest = image * weight
    return dest
end

function check_grouped_storage!(run!, image, out, stack, weights)
    T = eltype(out)
    pixels = T[i + 3j for i in axes(out, 1), j in axes(out, 2)]
    for gain in (1, 3, 1)
        copyto!(image, gain .* pixels)
        fill!(out, T(NaN))
        fill!(stack, T(NaN))
        run!()
        planes = Array(stack)
        for (i, weight) in pairs(weights)
            @test planes[:, :, i] == (gain * weight) .* pixels
        end
        @test all(isnan, planes[:, :, end])
        @test Array(out) == (gain * sum(weights)) .* pixels
    end
end

function check_grouped_allocations(run!::F, stats) where {F}
    calls = isnothing(stats) ? 0 : stats.alloc_count
    bytes = @allocated for _ in 1:16
        run!()
    end
    @test bytes == 0
    if !isnothing(stats)
        @test stats.alloc_count == calls
    end
end

function test_grouped_replay(sensor, out, stats)
    W = WavefrontSensors
    style = Backends.execution_style(out)
    strategy = W.grouped_accumulation_strategy(style, sensor)
    weights = (3, 1, 5)
    image = similar(out)
    stack = similar(out, size(out)..., length(weights) + 1)
    render!() = WavefrontSensors.accumulate_grouped_sources!(style, sensor, out, stack, weights,
        grouped_test_render!, image)
    check_grouped_storage!(render!, image, out, stack, weights)
    if out isa Array
        check_grouped_allocations(render!, stats)
        return
    end

    # The standalone reduction waits. Capture the same render and reduction
    # commands without the host wait, using the retained context throughout.
    context = Backends._prepare_device_execution_context(out)
    Backends.synchronize_backend!(style)
    Backends._with_prepared_device_execution_context(context) do
        function enqueue!()
            WavefrontSensors._render_grouped_sources!(strategy, sensor, out, stack, weights,
                grouped_test_render!, image)
            WavefrontSensors._enqueue_grouped_reduction!(style, out, stack, length(weights))
        end
        enqueue!()
        Backends._synchronize_context_blocking!(context)
        captured = Backends._capture_prepared_device_graph(enqueue!, context)
        function replay!()
            Backends._launch_prepared_device_graph!(captured, context)
            Backends._synchronize_context_blocking!(context)
        end
        check_grouped_storage!(replay!, image, out, stack, weights)
        check_grouped_allocations(replay!, stats)
    end
end

function test_grouped_sources(backend, stats=nothing)
    W = WavefrontSensors
    for T in (Float32, Float64)
        cpu = Telescope(; resolution=8, diameter=2, T)
        tel = Telescope(; resolution=8, diameter=2, T, backend)
        reference = PupilFunction(cpu)
        pupil = PupilFunction(tel)
        reference.opd .= T[(2i - j) * 1e-8 for i in 1:8, j in 1:8]
        copyto!(pupil.opd, reference.opd)
        sources = Asterism([Source(; band=:custom, wavelength=λ,
            photon_irradiance=rate, T) for (λ, rate) in ((650e-9, 2), (850e-9, 5))])
        for (sensor_type, workspace, render!, accumulate!) in (
                (PyramidWFS, W.pyramid_propagation_workspace, W.pyramid_intensity!,
                    W.accumulate_pyramid_asterism_intensity!),
                (BiOEdgeWFS, W.bi_o_edge_propagation_workspace, W.bi_o_edge_intensity!,
                    W.accumulate_bi_o_edge_asterism_intensity!))
            @testset "$sensor_type grouped intensities ($T)" begin
                options = (; pupil_samples=4, modulation=zero(T), T)
                single = sensor_type(cpu; options...)
                sensor = sensor_type(tel; options..., backend)
                out = workspace(sensor).intensity
                # Render the CPU sources separately, without grouped accumulation.
                expected = zeros(T, size(out))
                plane = similar(expected)
                for src in sources.sources
                    fill!(plane, T(NaN))
                    render!(plane, single, reference, src)
                    expected .+= plane
                end
                @test sum(expected) > 0
                style = Backends.execution_style(out)
                for _ in 1:2
                    fill!(out, T(NaN))
                    result = accumulate!(style, sensor, pupil, sources)
                    @test result === out
                    image = Array(result)
                    tol = T === Float32 ? 2e-5 : 2e-12
                    @test image ≈ expected rtol=tol
                    @test sum(Float64, image) ≈ sum(Float64, expected) rtol=tol
                end
                test_grouped_replay(sensor, out, stats)
            end
        end
    end
end
