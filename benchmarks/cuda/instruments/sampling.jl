# Refine one sampling choice at a time on the same angular detector window.
include("fidelity.jl")

function sampling_probes(root)
    source = camera_probes(root)
    # Freeze the entrance wavefront to isolate the response to the mirror.
    flat = zero(first(source).pupil_opd)
    return map(p -> merge(p, (; pupil_opd=flat)), source)
end

function sampled_images(root, branch, path, probes)
    GC.gc()
    CUDA.reclaim()
    cpu = fitted_graph(root, branch, path, first(probes), Array, StreamGraphExecution())
    gpu = fitted_graph(root, branch, path, first(probes), CuArray, CapturedGraphExecution())
    runner(gpu)
    images = map(probe -> response!(cpu, probe), probes)
    actual = map(probe -> response!(gpu, probe), probes)
    image_error = maximum(map(relative_error, actual, images))
    flux_error = maximum(map((a, b) -> abs(sum(a) / sum(b) - 1), actual, images))
    @test image_error < 5e-4 && flux_error < 5e-5
    @test images[1] != images[2] != images[3]
    return (; images, image_error, flux_error)
end

function check_lattice(model, base, grid, anchors, channels)
    @test !model["ghosts"] && model["labels"] == ["main"]
    @test model["grid"] == grid
    @test model["image_size"] == 221
    @test model["crop_start"] + 110 == grid ÷ 2
    @test length(model["wavelengths"]) == anchors
    @test length(model["channels"]) == channels
    for key in ("lod", "dx_output", "centre", "dm_base", "mode", "configuration")
        @test model[key] == base[key]
    end
    for key in ("artifact_sha256", "retained_fitted_screens", "band_width",
            "band_centre_m", "fitted_pixel_mtf", "spiders_sim_revision", "spectre_revision")
        @test model["provenance"][key] == base["provenance"][key]
    end
    # Channels are midpoints in wavenumber, not in wavelength.
    band = model["provenance"]
    centre = band["band_centre_m"]
    width = band["band_width"]
    edges = range(inv(centre * (1 + width / 2)), inv(centre * (1 - width / 2)),
        length=channels + 1)
    @test inv.(model["channels"]) ≈ (edges[1:end-1] .+ edges[2:end]) ./ 2 rtol=1e-12
end

function probe_response(frames)
    # The native DM probes are +0.01 and -0.015 on the same two actuators.
    return (frames[2] - frames[3]) / 0.025
end

function sampling(root, directory)
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    probes = sampling_probes(root)
    mask = fitted_region(root)
    base = YAML.load_file(joinpath(directory, "medium", "model.yaml"))
    reference = nothing
    for (name, grid, anchors, channels) in (("medium", 512, 3, 8),
            ("channels", 512, 3, 16), ("anchors", 512, 5, 8), ("grid", 1024, 3, 8))
        path = joinpath(directory, name, "model.yaml")
        model = YAML.load_file(path)
        check_lattice(model, base, grid, anchors, channels)
        f, u = map(branch -> sampled_images(root, branch, path, probes),
            ("scc", "scc_unfringed"))
        @test all(map(!=, f.images, u.images))
        signal = map((a, b) -> (a - b)[mask], f.images, u.images)
        current = (; fringed=f.images, unfringed=u.images, signal)
        isnothing(reference) && (reference = current)
        for key in keys(current)
            trial = current[key]
            original = reference[key]
            images = maximum(map(relative_error, trial, original))
            response = relative_error(probe_response(trial), probe_response(original))
            flux = key == :signal ? "" :
                maximum(map((a, b) -> abs(sum(a) / sum(b) - 1), trial, original))
            println("sampling ", join((name, grid, anchors, channels, key, images, response,
                flux, max(f.image_error, u.image_error), max(f.flux_error, u.flux_error),
                bytes2hex(open(sha256, path))), ','))
        end
        flush(stdout)
    end
end

@testset "Fitted main beam sampling" begin
    sampling(joinpath(abspath(ARGS[1]), "spiders"), abspath(ARGS[2]))
end
