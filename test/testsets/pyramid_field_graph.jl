# Complex pupil fields carry relative amplitude here; source radiometry is applied
# once by the graph adapter before the existing photon-rate ElectricField seam.
using Test
using YAML
using AdaptiveOpticsSim
using AdaptiveOpticsSim.AlgorithmGraphs
using AdaptiveOpticsSim.AlgorithmGraphs: prepared_graph_node, graph_node_capture_capability
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.WavefrontSensors
using AdaptiveOpticsSim.Backends

include(joinpath(@__DIR__, "..", "pyramid_reuse.jl"))
check_pyramid_reuse(Array)

function pyramid_field_graph(input, quantity; kwargs...)
    options = (resolution=size(input, 1), telescope_diameter_m=2.0,
        pupil_samples=size(input, 1), source_wavelength_m=750e-9,
        source_photon_irradiance_m2_s=9.0,
        modulation=2, modulation_points=4, diffraction_padding=2,
        opd_schema="test.pyramid.opd/1", field_schema="test.pyramid.field/1",
        photon_rate_schema="test.pyramid.rate/1")
    node = pyramid_rate_node(:pyramid; options..., input_quantity=quantity, kwargs...)
    definition = algorithm_graph((node,);
        inputs=(graph_input(:input, :pyramid => quantity, input),),
        outputs=(graph_output(:rate, :pyramid => :photon_rate),))
    return prepare_algorithm_graph(definition)
end

function pyramid_field_graph_allocation(graph)
    step_graph!(graph)
    return @allocated step_graph!(graph)
end

@testset "Pyramid graph complex pupil input" begin
    for T in (Float32, Float64)
        n = 8
        wavelength_m = T(750e-9)
        opd = T[20e-9 * (i - j) + 3e-9 * (i - 4)^2 for i in 1:n, j in 1:n]
        reference = pyramid_field_graph(opd, :opd; T=T)
        reference_owner = prepared_graph_node(reference, Val(:pyramid))
        pupil = reference_owner.prepared.input
        field = @. pupil.amplitude * cispi(T(2) * opd / wavelength_m)
        field_before = copy(field)
        graph = pyramid_field_graph(field, :electric_field; T=T)
        owner = prepared_graph_node(graph, Val(:pyramid))
        output = graph_output(graph, Val(:rate))
        @test owner.field_input === field
        @test owner.prepared.input.values !== field
        @test owner.prepared.output.values === output
        @test owner.prepared.front_end.source === nothing
        @test size(owner.prepared.input.values) == (n, n)
        @test isempty(owner.prepared.workspace.points.field)
        @test size(owner.prepared.workspace.points.focal_field) == (2n, 2n)
        @test owner.prepared.input.metadata.sampling == (T(2) / n, T(2) / n)
        @test owner.prepared.input.metadata.spectral.wavelength_m == wavelength_m
        @test graph_node_capture_capability(owner) isa AlgorithmGraphs.GraphNodeCaptureUnsupported
        @test @inferred(step_graph!(graph)) === graph
        step_graph!(reference)
        @test output ≈ graph_output(reference, Val(:rate)) rtol=100eps(T)
        @test field == field_before
        scale = T(3) * T(2) / n
        @test owner.prepared.input.values ≈ scale .* field rtol=eps(T)
        @test sum(output) ≈ sum(abs2, field) * scale^2 rtol=100eps(T)
        saved = copy(output)
        step_graph!(graph)
        @test output ≈ saved rtol=eps(T)
        @test pyramid_field_graph_allocation(graph) == 0

        # Piston is retained in the field, and cancels only in measured intensity.
        field .*= cis(T(0.73))
        step_graph!(graph)
        @test output ≈ saved rtol=100eps(T)
        field .= field_before
        conjugate_graph = pyramid_field_graph(conj.(field), :electric_field; T=T)
        step_graph!(conjugate_graph)
        @test !isapprox(graph_output(conjugate_graph, Val(:rate)), saved; rtol=T(1e-3))

        # Nonuniform illumination, including outside the nominal aperture, must
        # survive: applying the telescope mask again would fail this energy test.
        for j in 1:n, i in 1:n
            field[i, j] = T(0.3 + i / n) * cis(T(0.4 * i - 0.2 * j))
        end
        step_graph!(graph)
        @test owner.prepared.input.values ≈ scale .* field rtol=eps(T)
        @test sum(output) ≈ sum(abs2, field) * scale^2 rtol=100eps(T)
        @test pyramid_field_graph_allocation(graph) == 0
        @test_throws WavefrontSensors.WFSPreparationError prepare_wfs_optics(
            reference_owner.prepared.front_end,
            owner.prepared.input, owner.prepared.output)
        metadata = owner.prepared.input.metadata
        wrong_wavelength = OpticalPlaneMetadata(PupilPlane(), owner.prepared.input.values;
            coordinate_domain=MetricCoordinates(), sampling=metadata.sampling,
            spectral=MonochromaticChannel(T(500e-9)),
            normalization=PhotonRateNormalization(), spatial_measure=CellIntegratedMeasure(),
            coherence=CoherentFieldCombination())
        @test_throws WavefrontSensors.WFSPreparationError prepare_wfs_optics(
            owner.prepared.front_end,
            ElectricField(wrong_wavelength, owner.prepared.input.values), owner.prepared.output)
        replacement_field = ElectricField(metadata, copy(owner.prepared.input.values))
        @test_throws WavefrontSensors.WFSPreparationError form_wfs_optical_products!(
            owner.prepared.output, replacement_field, owner.prepared)
    end
end

@testset "Pyramid field declaration and file checks" begin
    options = (resolution=8, telescope_diameter_m=2.0, pupil_samples=8,
        source_wavelength_m=750e-9, source_photon_irradiance_m2_s=9.0,
        photon_rate_schema="test.pyramid.rate/1")
    @test_throws AlgorithmGraphError pyramid_rate_node(:pyramid; options...,
        input_quantity=:electric_field)
    @test_throws AlgorithmGraphError pyramid_rate_node(:pyramid; options...,
        input_quantity=:electric_field, field_schema="test.field/1",
        source_separation_arcsec=0.1)
    @test_throws AlgorithmGraphError pyramid_rate_node(:pyramid; options...,
        input_quantity=:other, field_schema="test.field/1")
    @test_throws AlgorithmGraphError pyramid_rate_node(:pyramid; options...)
    @test_throws AlgorithmGraphError pyramid_field_graph(zeros(ComplexF32, 8, 7), :electric_field)

    text = """
    schema_version: 1
    name: pyramid_field
    nodes:
    - name: pyramid
      type: pyramid_rate_f32
      config:
        resolution: 8
        telescope_diameter_m: 2.0
        pupil_samples: 8
        input_quantity: electric_field
        field_schema: test.pyramid.field/1
        source_wavelength_m: 7.5e-7
        source_photon_irradiance_m2_s: 9.0
        photon_rate_schema: test.pyramid.rate/1
    inputs:
    - name: field
      destination: pyramid.electric_field
      binding: field
    outputs:
    - name: rate
      source: pyramid.photon_rate
    """
    mktemp() do path, io
        write(io, text)
        close(io)
        field = ones(ComplexF32, 8, 8)
        definition = load_algorithm_graph(path; bindings=(; field))
        @test definition.nodes[1].config.input_quantity === :electric_field
        @test definition.nodes[1].config.field_schema == "test.pyramid.field/1"
        @test definition.nodes[1].config.opd_schema == ""
        graph = prepare_algorithm_graph(definition)
        @test prepared_graph_node(graph, Val(:pyramid)).field_input === field
        step_graph!(graph)
        @test sum(graph_output(graph, Val(:rate))) ≈ 36f0 rtol=1f-5
    end
end

@testset "Centered CPU rate propagation reuses the padded plane" begin
    for T in (Float32, Float64), centered in (true, false)
        n = 12
        opd = T[1e-8 * (2i - j) for i in 1:n, j in 1:n]
        graph = pyramid_field_graph(opd, :opd; T, psf_centering=centered)
        owner = prepared_graph_node(graph, Val(:pyramid))
        points = owner.prepared.workspace.points
        @test (points.focal_field === points.pupil_field) == centered
        # The camera sensor retains distinct diagnostic planes. Compare
        # the same physical tilts with the graph's rate-only workspace.
        telescope = Telescope(; resolution=n, diameter=T(2), T)
        sensor = PyramidWFS(telescope; pupil_samples=n, modulation=2,
            modulation_points=4, diffraction_padding=2, psf_centering=centered, T)
        reference = WavefrontSensors.pyramid_propagation_workspace(sensor)
        @test reference.focal_field !== reference.pupil_field
        pupil = owner.prepared.input
        source = owner.prepared.front_end.source
        for factor in (one(T), T(-0.5))
            opd .*= factor
            WavefrontSensors.pyramid_intensity_core!(reference.intensity, sensor, pupil, source)
            fill!(points.focal_field, Complex{T}(NaN))
            fill!(points.pupil_field, Complex{T}(NaN))
            fill!(owner.prepared.workspace.intensity, T(NaN))
            step_graph!(graph)
            @test owner.prepared.workspace.intensity ≈ reference.intensity rtol=100eps(T)
            centered && @test all(iszero, points.pupil_field)
        end
        @test pyramid_field_graph_allocation(graph) == 0
    end
end

@testset "Ordered intensity sums across CPU modulation batches" begin
    # At 2^precision, adding two ones separately rounds down twice. Adding
    # their partial sum instead changes the first pixel by one ULP.
    for T in (Float32, Float64)
        initial = T[isodd(i) ? maxintfloat(T) : i / 7 for i in 1:35, j in 1:13]
        planes = [T[isodd(i) ? 1 : k + j / 11 for i in 1:35, j in 1:13] for k in 1:13]
        expected = copy(initial)
        for count in 0:length(planes)
            count > 0 && (expected .+= planes[count])
            actual = copy(initial)
            WavefrontSensors._merge_pyramid_points!(actual, view(planes, 1:count))
            @test actual == expected
            # Reverse scheduling, an uneven pixel count and extra stale
            # planes catch overlap, missing tails and partial-batch reads.
            copyto!(actual, initial)
            for index in (count + 1):-1:1
                part = WavefrontSensors._PyramidPartition(index, count + 1, false)
                WavefrontSensors._merge_pyramid_partition!(actual, planes, part)
            end
            @test actual == expected
        end
        @test expected[1] != initial[1] + T(length(planes))
    end
end

@testset "CPU modulation partitions prepared Pyramid rates" begin
    W = WavefrontSensors
    @test_throws ArgumentError W.with_pyramid_workers(identity, 0)
    @test_throws ArgumentError W.with_pyramid_workers(identity, 1; scratch_bytes=-1)
    available = Backends._native_fftw() && Threads.nthreads(:default) > 1
    prepared(g) = prepared_graph_node(g, Val(:pyramid)).prepared
    function build(x, quantity, workers; scratch_bytes=256 * 1024^2, kwargs...)
        return W.with_pyramid_workers(workers; scratch_bytes) do
            pyramid_field_graph(x, quantity; kwargs...)
        end
    end
    for (T, n, centered) in ((Float32, 12, false), (Float64, 12, true),
            (Float32, 128, true), (Float32, 136, true))
        opd = T[1e-8 * (i - 2j) for i in 1:n, j in 1:n]
        for (quantity, x) in ((:opd, opd), (:electric_field, cispi.(opd ./ T(375e-9))))
            options = (; T, psf_centering=centered, modulation_points=5,
                diffraction_padding=n >= 128 ? 4 : 2, pupil_samples=n ÷ 2, binning=2)
            serial = pyramid_field_graph(x, quantity; options...)
            graph = build(x, quantity, 3; options...)
            p = prepared(graph)
            @test isnothing(prepared(serial).workers)
            @test isnothing(p.workers) == !available
            if available
                jobs = map(h -> h.job, p.workers.helpers)
                @test length(jobs) == min(3, Threads.nthreads(:default)) - 1
                @test p.workers.points == 5
                @test all(j -> j.workspace.pyramid_mask === p.workspace.pyramid_mask, jobs)
                @test all(j -> j.workspace.phasor === p.workspace.phasor, jobs)
                @test all(j -> isempty(j.workspace.points.field), jobs)
                planes = (p.workspace.points.focal_field,
                    (j.workspace.points.focal_field for j in jobs)...)
                @test allunique(objectid.(planes))
                if n >= 128
                    fields = p.workers.planes.fields
                    @test first(fields) === p.workspace.points.pupil_field
                    @test all(i -> fields[i + 1] === jobs[i].workspace.points.pupil_field,
                        eachindex(jobs))
                    @test all(j -> isnothing(j.workspace.intensity), jobs)
                else
                    @test all(i -> p.workers.planes[i] === jobs[i].workspace.intensity,
                        eachindex(jobs))
                end
            end
            for factor in (one(T), T(-0.5))
                x .*= factor
                step_graph!(serial)
                expected = copy(graph_output(serial, Val(:rate)))
                @test maximum(expected) > 0
                fill!(p.output.values, T(NaN))
                fill!(p.workspace.intensity, T(NaN))
                if available
                    for h in p.workers.helpers
                        scratch = h.job.workspace
                        isnothing(scratch.intensity) || fill!(scratch.intensity, T(NaN))
                        fill!(scratch.points.focal_field, Complex{T}(NaN))
                        fill!(scratch.points.pupil_field, Complex{T}(NaN))
                    end
                end
                step_graph!(graph)
                @test p.output.values == expected
                first_rate = copy(p.output.values)
                fill!(p.output.values, T(NaN))
                reset_graph!(graph)
                step_graph!(graph)
                @test p.output.values == first_rate
            end
            @test pyramid_field_graph_allocation(graph) == 0
            if available && n >= 128
                # Five points end with a caller-only batch on two workers
                # or a single helper on three workers.
                # Every helper must have finished its inverse partition.
                @test p.workspace.intensity == prepared(serial).workspace.intensity
                for h in p.workers.helpers
                    @test h.job.work isa W._PyramidPartition
                    @test isnothing(h.signal.job)
                    @test isnothing(h.signal.failure)
                end
            end
        end
    end

    opd = zeros(Float32, 16, 16)
    bytes = 32^2 * (sizeof(ComplexF32) + sizeof(Float32))
    @test isnothing(prepared(build(opd, :opd, 4; scratch_bytes=bytes - 1)).workers)
    @test isnothing(prepared(build(opd, :opd, 4; modulation=0)).workers)
    if available
        # A tiled helper owns one complex plane and its FFT tile.
        # A one-byte shortfall must exclude it.
        tiled = zeros(Float32, 128, 128)
        budget = (512^2 + 512 * 64) * sizeof(ComplexF32)
        small = build(tiled, :opd, 2; diffraction_padding=4, scratch_bytes=budget - 1)
        exact = build(tiled, :opd, 2; diffraction_padding=4, scratch_bytes=budget)
        @test isnothing(prepared(small).workers)
        @test length(prepared(exact).workers.helpers) == 1

        # Force a failure only in the helper's half of the final inverse.
        # The caller must drain that job and overwrite its partial sum on retry.
        stage = prepared(exact)
        step_graph!(exact)
        fields = stage.workers.planes.fields
        caller = W._PyramidTileBatch(collect(fields))
        saved = fields[2]
        fields[2] = zeros(ComplexF32, 511, 512) # FFTW rejects the wrong transform length.
        try
            @test_throws Base.CapturedException W._pyramid_batch!(stage.workspace,
                stage.front_end, stage.input, stage.workers.helpers, caller,
                W._PyramidPartition(1, 2, true))
        finally
            fields[2] = saved
        end
        helper = only(stage.workers.helpers)
        @test isnothing(helper.signal.job)
        @test isnothing(helper.signal.failure)
        fill!(stage.workspace.intensity, NaN)
        step_graph!(small)
        step_graph!(exact)
        @test stage.workspace.intensity == prepared(small).workspace.intensity

        graph = build(opd, :opd, 8; scratch_bytes=bytes, modulation_points=3)
        workers = prepared(graph).workers
        helper = only(workers.helpers)
        @test workers.points == 3
        # Force an out-of-range point on the helper. The caller must join it
        # before returning the error and the next exposure must still work.
        stage = prepared(graph)
        invalid = merge(workers, (; points=4))
        @test_throws Base.CapturedException W._prepared_pyramid_rate!(
            invalid, stage.front_end, stage.input, nothing, nothing)
        @test isnothing(helper.signal.job)
        @test isnothing(helper.signal.failure)
        # Make the caller fail at point 3 while a helper owns point 4.
        four = prepared(build(opd, :opd, 2))
        one_point = prepared(build(opd, :opd, 1; modulation=0))
        caller_error = try
            W._prepared_pyramid_rate!(four.workers, one_point.front_end,
                one_point.input, nothing, nothing)
            nothing
        catch err
            err
        end
        @test_throws typeof(caller_error) one_point.front_end.modulation.amplitude_weights[3]
        @test isnothing(only(four.workers.helpers).signal.job)
        step_graph!(graph)
        @test all(isfinite, prepared(graph).output.values)
        @test isnothing(helper.signal.failure)
        try
            Backends.set_fft_provider_threads!(2)
            @test isnothing(prepared(build(opd, :opd, 4)).workers)
        finally
            Backends.set_fft_provider_threads!(1)
        end
    end
end

@testset "Prepared Pyramid sampled path preserves serial point order" begin
    W = WavefrontSensors
    tel = Telescope(; resolution=16, diameter=8.0)
    pupil = PupilFunction(tel)
    pupil.opd .= [2e-8 * sinpi((i + 3j) / 8) for i in 1:16, j in 1:16]
    source = Source(; band=:custom, wavelength=750e-9, photon_irradiance=10.0)
    path = ((1.25, -0.75, 2), (-0.5, 1.5, 1), (0.0, 0.0, 0), (1.5, 0.5, 4))
    sensor = PyramidWFS(tel; pupil_samples=8, user_modulation_path=path,
        phase_mask_rotation_rad=0.23)
    front = PyramidOpticalFrontEnd(sensor, source)
    rate = photon_rate_map(front, pupil)
    serial = prepare_wfs_optics(front, pupil, rate)
    form_wfs_optical_products!(rate, pupil, serial)
    expected = copy(rate.values)
    parallel = W.with_pyramid_workers(8) do
        prepare_wfs_optics(front, pupil, rate)
    end
    if Backends._native_fftw() && Threads.nthreads(:default) > 1
        @test length(parallel.workers.helpers) == min(Threads.nthreads(:default), 4) - 1
    end
    fill!(rate.values, NaN)
    form_wfs_optical_products!(rate, pupil, parallel)
    @test rate.values == expected
end

@testset "CPU Pyramid worker tuning leaves the live bindings untouched" begin
    W = WavefrontSensors
    @test_throws ArgumentError W.with_pyramid_tuning(identity; max_workers=0)
    @test_throws ArgumentError W.with_pyramid_tuning(identity; scratch_bytes=-1)
    eligible = Backends._native_fftw() && Threads.nthreads(:default) >= 2
    for (T, quantity) in ((Float32, :opd), (Float64, :electric_field))
        values = quantity == :opd ? fill(T(NaN), 16, 16) : fill(Complex{T}(NaN), 16, 16)
        serial = pyramid_field_graph(values, quantity; modulation_points=5, T)
        stage = prepared_graph_node(serial, Val(:pyramid)).prepared
        fill!(stage.output.values, T(-7))
        # This limits even a large thread pool to one helper at 32².
        bytes = 32^2 * 3 * sizeof(T)
        logs, tuned = Test.collect_test_logs() do
            W.with_pyramid_tuning(; max_workers=4, scratch_bytes=bytes) do
                prepare_wfs_optics(stage.front_end, stage.input, stage.output)
            end
        end
        @test all(isnan, values)
        @test all(==(-7), stage.output.values)
        @test tuned.input === stage.input && tuned.output === stage.output
        selections = filter(r -> r.message == "CPU Pyramid modulation", logs)
        if eligible
            decision = only(selections).kwargs
            @test length(decision[:median_ms]) == 2
            @test decision[:selected] == argmin(decision[:median_ms])
            @test decision[:extra_bytes] == (decision[:selected] - 1) * bytes
            @test decision[:selected] == (isnothing(tuned.workers) ? 1 : 2)
        else
            @test isempty(selections) && isnothing(tuned.workers)
        end
        @test isnothing(prepare_wfs_optics(stage.front_end, stage.input, stage.output).workers)
        limited = W.with_pyramid_tuning(; scratch_bytes=bytes - 1) do
            prepare_wfs_optics(stage.front_end, stage.input, stage.output)
        end
        @test isnothing(limited.workers)
        # Change the live phase after the search. A helper retaining the
        # synthetic trial input would contribute the wrong intensity.
        for a in (0.2, -0.7)
            ripple = T[a * sinpi((i + 2j) / 16) for i in 1:16, j in 1:16]
            values .= quantity == :opd ? T(1e-7) .* ripple : cispi.(ripple)
            step_graph!(serial)
            expected = copy(stage.output.values)
            fill!(stage.output.values, T(NaN))
            form_wfs_optical_products!(stage.output, stage.input, tuned)
            @test stage.output.values == expected
        end
    end
end

@testset "Persistent CPU Pyramid worker selection" begin
    W = WavefrontSensors
    @test_throws ArgumentError W.with_pyramid_tuning(identity; cache_dir=" ")
    mktempdir() do dir
        values = Float32[1e-7 * cospi((2i + j) / 16) for i in 1:16, j in 1:16]
        graph = pyramid_field_graph(values, :opd; T=Float32)
        stage = prepared_graph_node(graph, Val(:pyramid)).prepared
        step_graph!(graph)
        reference = copy(stage.output.values)
        function prepare_cached(; cache_dir=dir, max_workers=2, scratch_bytes=1024^2,
                target=stage)
            return Test.collect_test_logs() do
                W.with_pyramid_tuning(; cache_dir, max_workers, scratch_bytes) do
                    prepare_wfs_optics(target.front_end, target.input, target.output)
                end
            end
        end
        function decision(logs)
            return only(filter(r -> r.message == "CPU Pyramid modulation", logs)).kwargs
        end
        fill!(stage.output.values, -1)
        @test isnothing(last(prepare_cached(; scratch_bytes=0)).workers)
        @test isempty(readdir(dir))
        first_logs, first_stage = prepare_cached()
        if !Backends._native_fftw() || Threads.nthreads(:default) == 1
            @test isempty(readdir(dir)) && isnothing(first_stage.workers)
            return
        end
        path = only(readdir(dir; join=true))
        @test !decision(first_logs)[:cache_hit]
        count = decision(first_logs)[:selected]
        @test first(W._read_pyramid_choice(path, 2)) == count
        next_logs, _ = prepare_cached()
        @test decision(next_logs)[:cache_hit]
        @test decision(next_logs)[:selected] == count
        @test !haskey(decision(next_logs), :median_ms)

        # Exercise both paths independently of which timing wins on this host.
        for workers in (1, 2)
            W._save_pyramid_choice(path, workers)
            fill!(stage.output.values, -1)
            logs, cached = prepare_cached()
            @test decision(logs)[:cache_hit] && decision(logs)[:selected] == workers
            @test isnothing(cached.workers) == (workers == 1)
            @test all(==(-1), stage.output.values)
            form_wfs_optical_products!(stage.output, stage.input, cached)
            @test stage.output.values == reference
        end
        saved = read(path)
        for broken in (UInt8[0xff], saved[1:end-1], vcat(saved, zeros(UInt8, 200)),
                W._pyramid_record(path, 3), W._pyramid_record(path, 0))
            write(path, broken)
            @test !decision(first(prepare_cached()))[:cache_hit]
            @test first(W._read_pyramid_choice(path, 2)) in 1:2
        end
        @test !decision(first(prepare_cached(; scratch_bytes=2 * 1024^2)))[:cache_hit]
        @test !decision(first(prepare_cached(; max_workers=3)))[:cache_hit]
        for (data, quantity, n, T) in ((values, :opd, 5, Float32),
                (Float64.(values), :opd, 4, Float64),
                (cispi.(values), :electric_field, 4, Float32))
            other = pyramid_field_graph(data, quantity; T, modulation_points=n)
            target = prepared_graph_node(other, Val(:pyramid)).prepared
            @test !decision(first(prepare_cached(; target)))[:cache_hit]
        end
        @test length(readdir(dir)) == 6
        @test all(p -> endswith(p, ".workers"), readdir(dir))
        other = first(filter(!=(path), readdir(dir; join=true)))
        write(path, read(other))
        @test !decision(first(prepare_cached()))[:cache_hit]
        # A regular file cannot serve as a cache directory.
        before = read(path)
        logs, _ = prepare_cached(; cache_dir=path)
        @test !decision(logs)[:cache_hit]
        @test read(path) == before
    end
end

@testset "Joint CPU Pyramid FFT and modulation tuning" begin
    W = WavefrontSensors
    pool = Threads.nthreads(:default)
    @test_throws ArgumentError W.with_pyramid_tuning(identity; max_fft_threads=0)
    @test W._pyramid_candidates(3, 5, 6) ==
        [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3), (4, 1), (5, 1)]
    @test !W._pyramid_fft_agrees(Float32[0, 2], Float32[1, 1])
    @test !W._pyramid_fft_agrees(Float64[NaN], Float64[1])
    for (T, quantity) in ((Float32, :opd), (Float64, :electric_field))
        values = quantity == :opd ? zeros(T, 16, 16) : ones(Complex{T}, 16, 16)
        graph = pyramid_field_graph(values, quantity; modulation_points=5, T)
        stage = prepared_graph_node(graph, Val(:pyramid)).prepared
        before = copy(values)
        fill!(stage.output.values, -1)
        mktempdir() do dir
            function build(; scratch_bytes=1024^2, max_fft_threads=3)
                Test.collect_test_logs() do
                    W.with_pyramid_tuning(; max_workers=2, max_fft_threads,
                            scratch_bytes, cache_dir=dir) do
                        prepare_wfs_optics(stage.front_end, stage.input, stage.output)
                    end
                end
            end
            logs, prepared = build()
            @test values == before && all(==(-1), stage.output.values)
            @test Backends.FFTW.get_num_threads() == 1
            if pool == 1 || !Backends._native_fftw()
                @test isnothing(prepared.workers) && isempty(readdir(dir))
                return
            end
            decision(records) = only(filter(r -> r.message == "CPU Pyramid modulation",
                records)).kwargs
            first_run = decision(logs)
            pairs = first_run[:candidates]
            @test all(((t, w),) -> t * w <= pool && w <= 2, pairs)
            @test pairs[argmin(first_run[:median_ms])] ==
                (first_run[:fft_threads], first_run[:selected])
            path = only(readdir(dir; join=true))
            # Exercise the cached threaded and mixed paths regardless of which
            # execution was fastest on this machine. Change the optical input
            # after preparation to detect stale bindings to the synthetic probe.
            for (index, (threads, workers)) in enumerate(pairs)
                threads == 1 && continue
                W._save_pyramid_choice(path, index)
                records, tuned = build()
                hit = decision(records)
                @test hit[:cache_hit] && hit[:fft_threads] == threads
                @test hit[:selected] == workers
                @test Backends.FFTW.get_num_threads() == 1
                for phase in (0.3, -0.9)
                    ripple = T[phase * sinpi((2i + 3j) / 16) for i in 1:16, j in 1:16]
                    values .= quantity == :opd ? T(1e-7) .* ripple : cispi.(ripple)
                    step_graph!(graph)
                    expected = copy(stage.output.values)
                    fill!(stage.output.values, T(NaN))
                    form_wfs_optical_products!(stage.output, stage.input, tuned)
                    @test isapprox(stage.output.values, expected; rtol=64eps(T))
                end
            end
            constrained = decision(first(build(; scratch_bytes=0)))
            @test !constrained[:cache_hit] && all(p -> last(p) == 1, constrained[:candidates])
            @test !decision(first(build(; max_fft_threads=1)))[:cache_hit]
        end
    end
end

@testset "Threaded plans on a tiled full Pyramid sensor" begin
    if Backends._native_fftw() && Threads.nthreads(:default) >= 2
        W = WavefrontSensors
        tel = Telescope(; resolution=128, diameter=8.0, T=Float32)
        pupil = PupilFunction(tel)
        source = Source(; band=:custom, wavelength=750e-9, photon_irradiance=10f0,
            T=Float32)
        sensor = PyramidWFS(tel; pupil_samples=64, modulation=2, modulation_points=5,
            diffraction_padding=4, T=Float32)
        front = PyramidOpticalFrontEnd(sensor, source)
        rate = photon_rate_map(front, pupil)
        serial = prepare_wfs_optics(front, pupil, rate)
        @test !isnothing(serial.workspace.column_fft.tiles)
        mktempdir() do cache_dir
            function build()
                W.with_pyramid_tuning(; max_workers=2, max_fft_threads=2, cache_dir) do
                    prepare_wfs_optics(front, pupil, rate)
                end
            end
            logs, _ = Test.collect_test_logs(build)
            pairs = only(filter(r -> r.message == "CPU Pyramid modulation", logs)).kwargs[:candidates]
            path = only(readdir(cache_dir; join=true))
            W._save_pyramid_choice(path, something(findfirst(==((1, 2)), pairs)), 64)
            tiled = build()
            @test tiled.workers.planes isa W._PyramidTileBatch
            # A width valid for single-threaded tiles cannot be restored
            # on the whole-axis FFT path.
            W._save_pyramid_choice(path, length(pairs), 16)
            records, _ = Test.collect_test_logs(build)
            @test !only(filter(r -> r.message == "CPU Pyramid modulation", records)).kwargs[:cache_hit]
            W._save_pyramid_choice(path, length(pairs))
            tuned = build()
            @test tuned.workers isa W._ThreadedPyramid
            @test tuned.workspace === serial.workspace
            for phase in (1f-7, -2f-8)
                pupil.opd .= [phase * sinpi((i + 3j) / 16) for i in 1:128, j in 1:128]
                form_wfs_optical_products!(rate, pupil, serial)
                expected = copy(rate.values)
                expected_field = copy(serial.workspace.pupil_field)
                fill!(rate.values, NaN)
                fill!(serial.workspace.pupil_field, ComplexF32(NaN))
                form_wfs_optical_products!(rate, pupil, tiled)
                @test rate.values == expected
                @test tiled.workspace.pupil_field == expected_field
                fill!(rate.values, NaN)
                form_wfs_optical_products!(rate, pupil, tuned)
                @test isapprox(rate.values, expected; rtol=64eps(Float32))
            end
        end

        # A 520-wide resized field retains its tile plans but needs full
        # transforms and a real intensity image per helper.
        W.ensure_pyramid_buffers!(sensor, 520, pupil)
        resized = photon_rate_map(front, pupil)
        reference = prepare_wfs_optics(front, pupil, resized)
        form_wfs_optical_products!(resized, pupil, reference)
        expected = copy(resized.values)
        budget = 520^2 * (sizeof(ComplexF32) + sizeof(Float32)) + 520 * 32 * sizeof(ComplexF32)
        for bytes in (budget - 1, budget)
            stage = W.with_pyramid_workers(2; scratch_bytes=bytes) do
                prepare_wfs_optics(front, pupil, resized)
            end
            if bytes < budget
                @test isnothing(stage.workers)
            else
                @test stage.workers.planes isa AbstractVector
                @test only(stage.workers.planes) isa Matrix{Float32}
                fill!(resized.values, NaN)
                form_wfs_optical_products!(resized, pupil, stage)
                @test resized.values == expected
            end
        end
    end
end

@testset "CPU Pyramid final inverse selection" begin
    W = WavefrontSensors
    # An attractive median with a slower tail must lose. Ties keep the
    # original block. Invalid trials cannot win on a partial sample.
    @test W._pyramid_width_index([5, 3, 4], [7, 8, 6]) == 3
    @test W._pyramid_width_index([5, 5, 4], [7, 6, 8]) == 1
    @test W._pyramid_width_index([5.0, Inf, 4.0], [7.0, Inf, 7.0]) == 3
    @test W._pyramid_width_index([Inf, 4.0], [Inf, 6.0]) == 1
    @test W._pyramid_widths(0) == (0,)
    @test W._pyramid_widths(32) == (32, 16)
    @test W._pyramid_widths(64) == (64, 32, 16)

    if Backends._native_fftw()
        # Cover a caller alone, complete teams, the last one-point batch
        # and an uneven split of the 544-wide inverse across workers.
        for (n, quantity, count) in ((128, :opd, 1), (136, :electric_field, 2))
            workers = min(count, Threads.nthreads(:default))
            values = quantity == :opd ? zeros(Float32, n, n) : ones(ComplexF32, n, n)
            function build()
                pyramid_field_graph(values, quantity; T=Float32, modulation_points=5,
                    diffraction_padding=4, pupil_samples=n ÷ 2, binning=2)
            end
            serial = build()
            parent = prepared_graph_node(serial, Val(:pyramid)).prepared
            width = n == 128 ? 64 : 32
            budget = (16n^2 + 4n * width) * sizeof(ComplexF32) * (workers - 1)
            mktempdir() do cache_dir
                function cached()
                    Test.collect_test_logs() do
                        W.with_pyramid_tuning(build; max_workers=count,
                            scratch_bytes=budget, cache_dir)
                    end
                end
                decision(logs) = only(filter(r -> r.message == "CPU Pyramid modulation",
                    logs)).kwargs
                logs, _ = cached()
                trials = only(filter(r -> r.message == "CPU Pyramid final inverse", logs)).kwargs
                @test trials[:widths] == W._pyramid_widths(width)
                @test trials[:final_width] == decision(logs)[:final_width]
                @test all(trials[:p95_ms] .>= trials[:median_ms])
                path = only(readdir(cache_dir; join=true))
                @test W._read_pyramid_choice(path, workers) ==
                    (decision(logs)[:selected], decision(logs)[:final_width])

                # Even a valid checksum cannot authorize an impossible width.
                W._save_pyramid_choice(path, workers, 2width)
                @test !decision(first(cached()))[:cache_hit]
                # The checksum must cover the width as well as the worker choice.
                write(path, replace(W._pyramid_record(path, workers, width),
                    "\t$width\t" => "\t16\t"))
                @test isnothing(W._read_pyramid_choice(path, workers))
                for final_width in W._pyramid_widths(width)
                    W._save_pyramid_choice(path, workers, final_width)
                    records, graph = cached()
                    hit = decision(records)
                    # A host may choose a different FFTW decomposition for
                    # narrower blocks. Reject it if rounding changed the probe.
                    if !hit[:cache_hit]
                        @test final_width != width
                        retry = only(filter(r -> r.message == "CPU Pyramid final inverse", records)).kwargs
                        @test isinf(retry[:median_ms][findfirst(==(final_width), retry[:widths])])
                        continue
                    end
                    @test hit[:final_width] == final_width
                    @test hit[:extra_bytes] == budget
                    @test !any(r -> r.message == "CPU Pyramid final inverse", records)
                    stage = prepared_graph_node(graph, Val(:pyramid)).prepared
                    if final_width != width
                        blocks = stage.workers.planes.detection
                        @test length(blocks) == workers
                        for (i, block) in enumerate(blocks)
                            owner = i == 1 ? stage.workspace : stage.workers.helpers[i - 1].job.workspace
                            @test size(block.tile) == (4n, final_width)
                            @test Base.parent(block.tile) === owner.points.column_fft.tiles.tile
                        end
                    end
                    for phase in (0.2f0, -0.7f0)
                        ripple = Float32[phase * cospi((5i + j) / n) for i in 1:n, j in 1:n]
                        values .= quantity == :opd ? 1f-7 .* ripple : cispi.(ripple)
                        step_graph!(serial)
                        expected = copy(parent.workspace.intensity)
                        fill!(stage.workspace.intensity, NaN32)
                        fill!(stage.output.values, NaN32)
                        step_graph!(graph)
                        @test stage.workspace.intensity == expected
                        @test stage.output.values == parent.output.values
                    end
                    @test pyramid_field_graph_allocation(graph) == 0
                end
            end
        end
    end
end
