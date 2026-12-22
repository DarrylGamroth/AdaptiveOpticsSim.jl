using Pkg

# Keep the fixed detector experiment confined to a new benchmark environment.
work, simulations = abspath.(ARGS)
snapshot = mkdir(joinpath(work, "aos"))
run(pipeline(`git archive 98e0641e Project.toml src ext data`, `tar -xf - -C $snapshot`))

function change(file, before, after)
    path = joinpath(snapshot, "src/wfs/pyramid", file)
    source = read(path, String)
    @assert count(before, source) == 1
    write(path, replace(source, before => chomp(after)))
end

change("setup.jl", "    # Only fixed geometry", """
    @assert resolution == 240 && pad == 960 && product === PyramidOpticalFrontEnd
    pad = parse(Int, ENV["PWFS_SIDE"])
    @assert pad in (960, 1000, 1024)
    # Only fixed geometry
""")
change("stages.jl", "side = size(pyramid_propagation_workspace(front_end).intensity, 1)",
    "side = 960")
change("stages.jl",
    "    return _pyramid_pupil_intensity!(out, front_end, input, front_end.modulation,\n" *
    "        amplitude_scale, cycles, launch, execute_fft!)", """
    _pyramid_pupil_intensity!(out, front_end, input, front_end.modulation,
        amplitude_scale, cycles, launch, execute_fft!)
    margin = (size(out, 1) - 960) ÷ 2
    active = (margin + 1):(margin + 960)
    return view(out, active, active)
""")

project = mkdir(joinpath(work, "env"))
cp(joinpath(simulations, "gpi2/Project.toml"), joinpath(project, "Project.toml"))
Pkg.activate(project)
Pkg.develop([PackageSpec(path=abspath(path))
    for path in (snapshot, "../Proper.jl", "../AdaptiveOpticsCalibration")])
Pkg.add([PackageSpec(name="MathDx", version=v"0.1.2"),
    PackageSpec(name="CUDA", version=v"6.6.0"), PackageSpec(name="FFTW", version=v"1.10.0")])
