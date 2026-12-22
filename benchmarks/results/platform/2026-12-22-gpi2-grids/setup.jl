using Pkg

# Keep the fixed detector experiment confined to a new benchmark environment.
work, simulations = abspath.(ARGS[1:2])
project_file = length(ARGS) == 3 ? abspath(ARGS[3]) : joinpath(simulations, "gpi2/Project.toml")
snapshot = mkdir(joinpath(work, "aos"))
run(pipeline(`git archive 98e0641e Project.toml src ext data`, `tar -xf - -C $snapshot`))

function change(file, before, after)
    path = joinpath(snapshot, "src/wfs/pyramid", file)
    source = read(path, String)
    @assert count(before, source) == 1
    write(path, replace(source, before => chomp(after)))
end

change("setup.jl", "    # Only fixed geometry", """
    if product === PyramidOpticalFrontEnd && haskey(ENV, "PWFS_SIDE")
        requested = parse(Int, ENV["PWFS_SIDE"])
        requested >= pad && iseven(requested - pad) ||
            throw(ArgumentError("the original detector must fit symmetrically"))
        pad = requested
    end
    # Only fixed geometry
""")
change("stages.jl", "    side = size(pyramid_propagation_workspace(front_end).intensity, 1)", """
    mask = front_end.phase_mask
    side = if isnothing(mask.n_pix_separation)
        pupil_resolution * mask.diffraction_padding
    else
        pyramid_native_frame_size(front_end.pupil_samples, mask.n_pix_separation,
            mask.n_pix_edge) * div(pupil_resolution, front_end.pupil_samples)
    end
""")
change("stages.jl", "function pyramid_output_dimensions(", """
function _detector_window(native, output, factor)
    width = size(output.values, 1) * factor
    margin = (size(native, 1) - width) ÷ 2
    active = (margin + 1):(margin + width)
    return view(native, active, active)
end

function pyramid_output_dimensions(
""")
change("stages.jl", "bin2d!(output.values, native, factor)",
    "bin2d!(output.values, _detector_window(native, output, factor), factor)")
change("stages.jl", "_enqueue_binned_rate!(output, native, factor)",
    "_enqueue_binned_rate!(output, _detector_window(native, output, factor), factor)")

project = mkdir(joinpath(work, "env"))
cp(project_file, joinpath(project, "Project.toml"))
Pkg.activate(project)
Pkg.develop([PackageSpec(path=abspath(path))
    for path in (snapshot, "../Proper.jl", "../AdaptiveOpticsCalibration")])
Pkg.add([PackageSpec(name="MathDx", version=v"0.1.2"),
    PackageSpec(name="CUDA", version=v"6.6.0"), PackageSpec(name="FFTW", version=v"1.10.0")])
