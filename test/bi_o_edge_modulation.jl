# Independent dense reference for a sharp split and for a six-pixel
# transition ending four rows either side of the center.
function reference_edge_masks(::Type{T}, n, grey) where {T}
    half = n ÷ 2
    transmission = T[j <= half for i in 1:n, j in 1:n]
    if grey
        ramp = T[1, 0.75, 0.5, 0.5, 0.25, 0]
        transmission[half-3:half+4, half-2:half+3] .= transpose(ramp)
    end
    a = sqrt.(transmission)
    b = sqrt.(one(T) .- transmission)
    return cat(a, b, transpose(a), transpose(b); dims=3)
end

# Compute each tilt explicitly on the host with a dense phase and a full FFT.
# Keep the four masks distinct so a swapped tile or a stale spectrum is visible.
function dense_edge_reference(field, policy, masks, centered)
    fftw = AdaptiveOpticsSim.FFTW
    T = real(eltype(field))
    n = size(field, 1)
    pad = size(masks, 1)
    active = div(pad - n, 2) .+ (1:n)
    dense = Optics.prepare_focal_plane_modulation(policy, n, zeros(T, n, n), T)
    center = Complex{T}[cispi((pad - 1) * (i + j - 2) / pad) for i in 1:pad, j in 1:pad]
    result = zeros(T, 2pad, 2pad)
    for point in axes(dense.phases, 3)
        plane = zeros(Complex{T}, pad, pad)
        plane[active, active] .= field .* dense.phases[:, :, point]
        spectrum = centered ? fftw.fft(plane .* center) : fftw.fftshift(fftw.fft(plane))
        for (k, (row, col)) in enumerate(((0, 0), (0, pad), (pad, 0), (pad, pad)))
            image = abs2.(fftw.ifft(spectrum .* masks[:, :, k]))
            result[row .+ (1:pad), col .+ (1:pad)] .+= dense.amplitude_weights[point]^2 .* image
        end
    end
    return result
end

function edge_replay!(graph, context)
    Backends._with_prepared_device_execution_context(context) do
        Backends._launch_prepared_device_graph!(graph, context)
        Backends._synchronize_context_blocking!(context)
    end
    return nothing
end

function check_edge_replay(rate, input, plan, stats, expected, cleared, rtol)
    storage = input isa PupilFunction ? input.opd : input.values
    original = Array(storage)
    style = Backends.execution_style(storage)
    Backends.synchronize_backend!(style)
    context = Backends._prepare_device_execution_context(rate.values)
    graph = Backends._with_prepared_device_execution_context(context) do
        WavefrontSensors.enqueue_wfs_optical_products!(rate, input, plan)
        Backends._synchronize_context_blocking!(context)
        Backends._capture_prepared_device_graph(context) do
            WavefrontSensors.enqueue_wfs_optical_products!(rate, input, plan)
        end
    end
    GC.gc(true)
    for (values, reference) in ((zero(original), cleared), (original, expected))
        copyto!(storage, values)
        fill!(rate.values, NaN)
        Backends.synchronize_backend!(style)
        GC.@preserve plan edge_replay!(graph, context)
        actual = Array(rate.values)
        @test all(isfinite, actual)
        @test actual ≈ reference rtol=rtol
    end
    calls = stats.alloc_count
    GC.@preserve plan begin
        @test (@allocated edge_replay!(graph, context)) == 0
    end
    @test stats.alloc_count == calls
end

function check_edge_modulation(backend, stats=nothing)
    @testset "Bi-O-edge weighted tilts ($T, centered=$centered)" for
            T in (Float32, Float64), centered in (true, false)
        n = 8
        tel = Telescope(; resolution=n, diameter=T(n), T, backend)
        source = Source(; band=:custom, wavelength=T(0.75e-6), photon_irradiance=T(4), T)
        pupil = PupilFunction(tel; T, backend)
        opd = T[1e-8 * (i^2 - j) for i in 1:n, j in 1:n]
        copyto!(pupil.opd, opd)
        incident = 2 .* Array(pupil.amplitude) .* cispi.(T(2) / T(0.75e-6) .* opd)
        field = ElectricField(pupil, source; T)
        copyto!(field.values, incident)
        path = ((1.3, 0.7, 0.0), (-0.4, 1.1, 2.0), (-0.9, -0.5, 1.0))
        grey = centered
        sensor = BiOEdgeWFS(tel; pupil_samples=n, psf_centering=centered,
            grey_width=grey ? 1.5 : 0, grey_length=grey ? 2 : false,
            user_modulation_path=path, T, backend)
        modulation = sensor.front_end.modulation
        @test modulation isa Optics.PreparedSeparableFocalPlaneModulation
        ws = sensor.front_end.propagation.workspace
        @test size(ws.field) == (n, n)
        @test isempty(ws.asterism_stack)
        @test isempty(ws.temp) && isempty(ws.scratch)
        @test isempty(ws.fft_buffer) == centered
        masks = reference_edge_masks(T, 2n, grey)
        @test size(ws.bi_o_edge_masks.profiles) == (2n, 2)
        if isnothing(stats)
            @test Array(ws.bi_o_edge_masks) ≈ masks rtol=2eps(T)
        end
        expected = dense_edge_reference(incident, modulation.policy, masks, centered)
        rtol = T === Float32 ? 3e-5 : 2e-12
        for (input, src) in ((pupil, source), (field, nothing))
            front = BiOEdgeOpticalFrontEnd(sensor, src)
            rate = photon_rate_map(front, input)
            plan = prepare_wfs_optics(front, input, rate)
            fill!(rate.values, NaN)
            form_wfs_optical_products!(rate, input, plan)
            actual = Array(rate.values)
            @test actual ≈ expected rtol=rtol
            @test sum(actual) ≈ sum(expected) rtol=rtol
            if isnothing(stats)
                @test (@allocated form_wfs_optical_products!(rate, input, plan)) == 0
            elseif centered
                # Zero OPD retains the aperture. Zero field removes all light.
                cleared = input isa PupilFunction ?
                    dense_edge_reference(2 .* Array(pupil.amplitude), modulation.policy,
                        masks, centered) : zero(expected)
                check_edge_replay(rate, input, plan, stats, expected, cleared, rtol)
            end
        end
    end
end
