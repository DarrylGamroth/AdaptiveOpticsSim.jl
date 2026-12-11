# Integrate the sampled pupil's pairwise interference terms analytically.
# This oracle uses no FFT, detector interpolation matrix, or fitted scale.
function sh_integrated_spot(pupil, pixels, pad, ratio, half_pixel_shift)
    n = size(pupil, 1)
    centers = (collect(1:pixels) .- (pixels + 1) / 2 .+ half_pixel_shift / 2) .* ratio
    integrals = [ratio / pad * sinc((i - j) * ratio / pad) *
        cispi(-2 * (i - j) * center / pad)
        for center in centers, i in 1:n, j in 1:n]
    out = zeros(pixels, pixels)
    for a in CartesianIndices(pupil), b in CartesianIndices(pupil)
        product = pupil[a] * conj(pupil[b])
        for v in 1:pixels, u in 1:pixels
            out[u, v] += real(product * integrals[u, a[1], b[1]] * integrals[v, a[2], b[2]])
        end
    end
    return out
end

function test_sh_fourier_sampling(storage)
    @testset "Integrated lenslet spots ($T, $sub, shift=$shift)" for
            T in (Float32, Float64), sub in (5, 6), shift in (false, true)
        n, pixels, pad = 4sub, 8, 3sub
        wavelength = T(800e-9)
        scale = 1.25 * wavelength * (180 * 3600 / π) / 3
        node = shack_hartmann_rate_node(:sh; resolution=n, telescope_diameter_m=4,
            n_lenslets=4, n_pix_subap=pixels, diffraction_padding=3,
            pixel_scale_arcsec=scale, half_pixel_shift=shift, detector_sampling=:fourier,
            valid_subaperture_threshold=0.6, source_wavelength_m=wavelength,
            source_photon_irradiance_m2_s=1, opd_schema="test.opd/1",
            photon_rate_schema="test.rate/1", T)
        h = T[1e-8 * (2i - j + sin(i + 3j)) for i in 1:n, j in 1:n]
        opd = storage(copy(h))
        definition = algorithm_graph((node,); name=:fourier_sampling,
            inputs=(graph_input(:opd, :sh => :opd, opd),),
            outputs=(graph_output(:rate, :sh => :photon_rate),))
        target = Backends.compute_device(opd)
        stream = prepare_algorithm_graph(definition; target, execution=StreamGraphExecution())
        p = AlgorithmGraphs.prepared_graph_node(stream, Val(:sh)).prepared
        @test Backends.compute_device(p.plan.pixel_integration.weights) == target
        @test size(p.workspace.fft_stack, 1) == pad
        mask = p.optics.front_end.layout.valid_mask_host
        @test any(mask) && !all(mask)
        amplitude = Float64.(Array(p.input.amplitude))
        field = amplitude .* cispi.(2 .* Float64.(h) ./ Float64(wavelength)) ./ sub
        expected = zeros(4pixels, 4pixels)
        for j in 1:4, i in 1:4
            mask[i, j] || continue
            pupil = field[(i-1)*sub+1:i*sub, (j-1)*sub+1:j*sub]
            expected[(i-1)*pixels+1:i*pixels, (j-1)*pixels+1:j*pixels] .=
                sh_integrated_spot(pupil, pixels, pad, Float64(p.workspace.sampling_ratio), shift)
        end
        graphs = if storage === Array
            (stream,)
        else
            captured = prepare_algorithm_graph(definition; target, execution=CapturedGraphExecution())
            @test captured_graph_node_count(captured) == 1
            (stream, captured)
        end
        tol = T === Float32 ? 3e-6 : 2e-13
        for graph in graphs
            step_graph!(graph)
            out = Array(graph_output(graph, Val(:rate)))
            @test out ≈ expected rtol=tol
            @test sum(Float64, out) ≈ sum(expected) rtol=tol
            @test all(iszero, out[expected .== 0])
            copyto!(opd, -h)
            Backends.synchronize_backend!(Backends.execution_style(opd))
            step_graph!(graph)
            @test Array(graph_output(graph, Val(:rate))) != out
            reset_graph!(graph)
            copyto!(opd, h)
            Backends.synchronize_backend!(Backends.execution_style(opd))
            step_graph!(graph)
            @test Array(graph_output(graph, Val(:rate))) ≈ expected rtol=tol
        end
        if storage !== Array
            captured = last(graphs)
            step_graph!(captured)
            @test @allocated(step_graph!(captured)) == 0
        end
    end
end

# High but representable flux distinguishes amplitude normalization from
# squaring an unnormalized FFT and attempting to repair the range afterwards.
function test_wfs_fft_range(storage)
    @testset "Wavefront sensor FFT range ($T)" for T in (Float32, Float64)
        flux = floatmax(T) / 32
        for mode in (:cell_overlap, :fourier)
            opd = storage(zeros(T, 16, 16))
            function graph_at(irradiance)
                node = shack_hartmann_rate_node(:sh; resolution=16, telescope_diameter_m=1,
                    n_lenslets=1, n_pix_subap=20, diffraction_padding=2,
                    pixel_scale_arcsec=1.31 * 589e-9 * (180 * 3600 / π) / 2,
                    detector_sampling=mode, source_wavelength_m=589e-9,
                    source_photon_irradiance_m2_s=irradiance, opd_schema="test.opd/1",
                    photon_rate_schema="test.rate/1", T)
                definition = algorithm_graph((node,); name=:wfs_range,
                    inputs=(graph_input(:opd, :sh => :opd, opd),),
                    outputs=(graph_output(:rate, :sh => :photon_rate),))
                graph = prepare_algorithm_graph(definition; target=Backends.compute_device(opd),
                    execution=storage === Array ? StreamGraphExecution() : CapturedGraphExecution())
                step_graph!(graph)
                return Array(graph_output(graph, Val(:rate)))
            end
            expected, bright = graph_at(one(T)), graph_at(flux)
            @test all(isfinite, bright)
            @test bright ./ flux ≈ expected rtol=64eps(T)
        end
        if storage !== Array
            side, count = 16, 16
            z = sqrt(floatmax(T)) / 2
            stack = storage(fill(complex(z), side, side, count))
            out = storage(fill(T(NaN), side, side))
            Backends.launch_kernel!(Backends.execution_style(out),
                WavefrontSensors.pyramid_modulation_batch_intensity_kernel!, out, stack,
                WavefrontSensors.pyramid_bfft_amplitude_scale(T, side), 1; ndrange=size(out))
            expected = T(count * (BigFloat(z) / side^2)^2)
            @test all(v -> isapprox(v, expected; rtol=16eps(T)), Array(out))
        end
    end
end
