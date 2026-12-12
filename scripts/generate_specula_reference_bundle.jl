using DelimitedFiles
using TOML

# Load the same domain imports and reference harness as the regression runner.
include(joinpath(@__DIR__, "..", "test", "runtests_head.jl"))

function specula_reference_cases()
    return Dict{String,Dict{String,Any}}(
        "atmospheric_geometric_intensity" => Dict(
            "baseline" => "specula",
            "kind" => "atmospheric_intensity",
            "data" => "atmospheric_geometric_intensity.txt",
            "atol" => 1e-10,
            "rtol" => 1e-10,
            "specula_test" => "test_atmo_propagation.py::TestAtmoPropagation::test_quarter_array_extraction",
            "specula_contract" => "deterministic geometric layered propagation yields a stable off-axis atmospheric intensity surface",
            "telescope" => Dict(
                "resolution" => 24,
                "diameter" => 8.0,
                "sampling_time" => 1e-3,
                "central_obstruction" => 0.0,
            ),
            "source" => Dict(
                "kind" => "ngs",
                "band" => "I",
                "magnitude" => 0.0,
                "coordinates" => [4.0, 30.0],
            ),
            "atmosphere" => Dict(
                "kind" => "finite",
                "r0" => 0.2,
                "reference_wavelength_m" => 500e-9,
                "L0" => 25.0,
                "fractional_cn2" => [0.7, 0.3],
                "wind_speed" => [8.0, 4.0],
                "wind_direction" => [0.0, 90.0],
                "altitude" => [0.0, 5000.0],
                "advance_seed" => 7,
                "advance_steps" => 1,
            ),
            "propagation" => Dict(
                "kind" => "geometric",
                "zero_padding" => 2,
            ),
        ),
        "atmospheric_fresnel_intensity" => Dict(
            "baseline" => "specula",
            "kind" => "atmospheric_intensity",
            "data" => "atmospheric_fresnel_intensity.txt",
            "atol" => 1e-10,
            "rtol" => 1e-10,
            "specula_test" => "test_physical_propagation.py::TestPhysicalPropagation::test_physicalProp",
            "specula_contract" => "layered Fresnel atmospheric propagation yields a stable detector-plane intensity surface for a deterministic phase screen",
            "telescope" => Dict(
                "resolution" => 24,
                "diameter" => 8.0,
                "sampling_time" => 1e-3,
                "central_obstruction" => 0.0,
            ),
            "source" => Dict(
                "kind" => "ngs",
                "band" => "I",
                "magnitude" => 0.0,
                "coordinates" => [3.0, 70.0],
            ),
            "atmosphere" => Dict(
                "kind" => "finite",
                "r0" => 0.2,
                "reference_wavelength_m" => 500e-9,
                "L0" => 25.0,
                "fractional_cn2" => [1.0],
                "wind_speed" => [6.0],
                "wind_direction" => [45.0],
                "altitude" => [3500.0],
                "advance_seed" => 11,
                "advance_steps" => 1,
            ),
            "propagation" => Dict(
                "kind" => "layered_fresnel",
                "zero_padding" => 2,
                "band_limit_factor" => 1.0,
            ),
        ),
        "atmospheric_chromatic_intensity" => Dict(
            "baseline" => "specula",
            "kind" => "atmospheric_intensity",
            "data" => "atmospheric_chromatic_intensity.txt",
            "atol" => 1e-10,
            "rtol" => 1e-10,
            "specula_test" => "test_atmo_propagation.py::TestAtmoPropagation::test_atmo_chromatic_shift_switches",
            "specula_contract" => "spectral atmospheric propagation with a chromatic reference wavelength yields a stable broad-band intensity surface",
            "telescope" => Dict(
                "resolution" => 24,
                "diameter" => 8.0,
                "sampling_time" => 1e-3,
                "central_obstruction" => 0.0,
            ),
            "source" => Dict(
                "kind" => "ngs",
                "band" => "I",
                "magnitude" => 0.0,
                "coordinates" => [12.0, 35.0],
                "spectrum" => Dict(
                    "wavelengths" => [0.79e-6, 1.215e-6],
                    "weights" => [0.6, 0.4],
                ),
            ),
            "atmosphere" => Dict(
                "kind" => "finite",
                "r0" => 0.2,
                "reference_wavelength_m" => 500e-9,
                "L0" => 25.0,
                "fractional_cn2" => [0.4, 0.6],
                "wind_speed" => [5.0, 9.0],
                "wind_direction" => [0.0, 120.0],
                "altitude" => [0.0, 10000.0],
                "advance_seed" => 19,
                "advance_steps" => 1,
            ),
            "propagation" => Dict(
                "kind" => "geometric",
                "zero_padding" => 2,
                "chromatic_reference_wavelength" => 0.589e-6,
            ),
        ),
        "shack_hartmann_polychromatic_frame" => Dict(
            "baseline" => "specula",
            "kind" => "shack_hartmann_frame",
            "data" => "shack_hartmann_polychromatic_frame.txt",
            "atol" => 1e-10,
            "rtol" => 1e-10,
            "specula_test" => "test_poly_chrom_sh.py::TestPolyChromSH::test_polychrom_sh_basic",
            "specula_contract" => "the retired distinct-wavelength Shack-Hartmann index-grid approximation is preserved only as frozen external-reference characterization, not as a maintained production surface",
            "telescope" => Dict(
                "resolution" => 120,
                "diameter" => 8.0,
                "sampling_time" => 1e-3,
                "central_obstruction" => 0.0,
            ),
            "source" => Dict(
                "kind" => "ngs",
                "band" => "I",
                "magnitude" => 0.0,
                "spectrum" => Dict(
                    "wavelengths" => [500e-9, 600e-9, 700e-9],
                    "weights" => [0.8, 1.0, 0.6],
                ),
            ),
            "wfs" => Dict(
                "n_lenslets" => 1,
                "threshold" => 0.0,
                "mode" => "diffractive",
                "n_pix_subap" => 20,
                "pixel_scale" => 0.1,
            ),
            "opd" => Dict(
                "kind" => "zeros",
            ),
        ),
        "pyramid_polychromatic_frame" => Dict(
            "baseline" => "specula",
            "kind" => "pyramid_frame",
            "data" => "pyramid_polychromatic_frame.txt",
            "atol" => 1e-10,
            "rtol" => 1e-10,
            "specula_test" => "test_poly_chrom_pyramid.py::TestPolyCromPyramid::test_basic_output_shape",
            "specula_contract" => "polychromatic pyramid sensing yields a stable sampled detector-plane frame on the maintained Julia surface",
            "telescope" => Dict(
                "resolution" => 120,
                "diameter" => 8.0,
                "sampling_time" => 1e-3,
                "central_obstruction" => 0.0,
            ),
            "source" => Dict(
                "kind" => "ngs",
                "band" => "I",
                "magnitude" => 0.0,
                "spectrum" => Dict(
                    "wavelengths" => [500e-9, 600e-9],
                    "weights" => [1.0, 1.0],
                ),
            ),
            "wfs" => Dict(
                "pupil_samples" => 30,
                "threshold" => 0.0,
                "mode" => "diffractive",
                "modulation" => 3.0,
                "modulation_span" => "first_to_last_center",
                "modulation_points" => 16,
                "diffraction_padding" => 2,
                "n_pix_separation" => 20,
                "n_pix_edge" => 10,
                "binning" => 1,
            ),
            "opd" => Dict(
                "kind" => "zeros",
            ),
        ),
    )
end

function build_specula_manifest(root::AbstractString, selected=String[])
    cases = specula_reference_cases()
    all(id -> haskey(cases, id), selected) || error("unknown reference case")
    manifest = isempty(selected) ? Dict{String,Any}(
        "version" => 1,
        "metadata" => Dict(
            "baseline" => "specula",
            "bundle_kind" => "contract_bundle",
            "description" => "Frozen SPECULA-targeted reference cases derived from maintained local scenarios aligned to SPECULA test contracts.",
            "specula_repo_path" => abspath(joinpath(@__DIR__, "..", "..", "SPECULA")),
        ),
        "cases" => Dict{String,Any}(),
    ) : TOML.parsefile(joinpath(root, "manifest.toml"))
    mkpath(root)
    for id in sort!(isempty(selected) ? collect(keys(cases)) : selected)
        case_cfg = deepcopy(cases[id])
        kind = Symbol(case_cfg["kind"])
        baseline = parse_reference_baseline(kind, case_cfg)
        case = ReferenceCase(id, kind, baseline, joinpath(root, case_cfg["data"]), (), 0.0, 0.0, case_cfg)
        actual = compute_reference_expected(case)
        case_cfg["shape"] = collect(size(actual))
        open(joinpath(root, case_cfg["data"]), "w") do io
            println(io, "# Generated local contract snapshot; not an external SPECULA measurement.")
            println(io, "# Regenerate: julia --project scripts/generate_specula_reference_bundle.jl test/reference_data_specula ", id)
            writedlm(io, actual)
        end
        manifest["cases"][id] = case_cfg
    end
    return manifest
end

function main(args)
    root = length(args) >= 1 ? abspath(args[1]) : abspath(joinpath(@__DIR__, "..", "test", "reference_data_specula"))
    path = joinpath(root, "manifest.toml")
    previous = isfile(path) ? TOML.parsefile(path) : nothing
    manifest = build_specula_manifest(root, String.(args[2:end]))
    if manifest != previous
        open(path, "w") do io
            println(io, "# Generated by scripts/generate_specula_reference_bundle.jl")
            TOML.print(io, manifest)
        end
    end
    println(root)
end

main(ARGS)
