# The production archives serialize matrices in row-major order.
function archived(s, name)
    bundle = s.name == "cal2" ? "chopped-calibration-cred2-roi-f32-20261129" : "scc-calibration"
    path = joinpath(root, s.name, "generated", bundle, "scc", "artifacts", "$name.fits")
    return FITS(path) do io
        permutedims(read(io[1]))
    end
end

function register(s)
    binding(key) = IC.binding_values(s.source, s.settings, s.source.document["bindings"][key])
    if s.name == "spiders"
        active = findall(vec(binding("dm_direct")) .!= 0)
        coords = permutedims(binding("dm_coordinates"))[active, :] ./
            Float32(s.recipe["mirror_response"]["coordinate_radius"])
        completion = binding("dm_completion")
        @assert completion[active, :] == I
        support = binding("dm_support") .!= 0
        amplitude = binding("pupil_amplitude")
        control = trues(length(active))
        mask = binding("scc_pixel_mask") .!= 0
        @assert mask == archived(s, "scc-pixel-mask")
    else
        g = s.response.geometry
        coords = permutedims(IC.actuator_coordinates(g.description;
            pupil_registration=g.registration))
        pupil = s.source.instrument.document["deformable_mirrors"]["tweeter"]["pupil"]
        control = pupil["inner_radius"]^2 .< vec(sum(abs2, coords; dims=2)) .<=
            pupil["outer_radius"]^2
        completion = I
        field(kind) = IC.binding_values(s.source, s.settings,
            Dict("kind" => kind, "resolution" => "pupil_resolution", "type" => "Float32"))
        amplitude = permutedims(field("pupil_amplitude"))
        support = field("pupil_support") .!= 0
        mask = trues(size(graph_output(s.scc, :intensity)))
    end
    @assert support == archived(s, "pupil-support")
    for graph in (s.scc, s.unfringed, s.llowfs)
        isnothing(graph) && continue
        AlgorithmGraphs.copyto_graph_input!(graph, :pupil_amplitude, Matrix{Float32}(amplitude))
    end
    return (; s, coords, control, completion, support, mask)
end

function frequencies(s, modes)
    first_four = [Tuple(round.(Int, 2 .* f)) for f in s.recipe["spatial_frequencies"]]
    rmin = s.name == "spiders" ? 4 : 1
    shell = [(i, j) for i in 0:13 for j in -13:13
        if (i > 0 || j > 0) && rmin^2 <= i^2 + j^2 <= 13^2]
    sort!(shell; by=f -> (sum(abs2, f), abs(last(f)), last(f)))
    pairs = unique(vcat(first_four, shell))[1:div(modes, 2)]
    return Float32[f[j] / 2 for f in pairs, j in 1:2]
end

function mirror_basis(reg, modes)
    s = reg.s
    freq = frequencies(s, modes)
    probes = AC.ProbeBases
    method = probes.SpatialSinusoidalPushPull(ones(Float32, modes);
        normalization=:peak, minimum_sampled_peak=1e-6)
    spec = probes.SpatialSinusoidalSpecification(reg.coords, freq)
    commands = Matrix{Float32}(transpose(AC.prepare(method, spec).basis))
    commands[.!reg.control, :] .= 0
    pupil = zeros(Float32, count(reg.support), modes)
    probe = Float32(get(get(s.recipe, "mirror_response", Dict()), "normalization_probe",
        s.recipe["poke_m"]))
    for j in axes(commands, 2)
        cmd = reg.completion * (probe .* commands[:, j])
        opd = s.response.surface(cmd)
        response = (opd .- s.flat)[reg.support] ./ probe
        response .-= mean(response)
        rms = sqrt(sum(abs2, response) / length(response))
        commands[:, j] ./= rms
        pupil[:, j] .= response ./ rms
    end
    return (; freq, pupil, commands, physical=reg.completion * commands)
end

function frame(s, graph, opd)
    if s.name == "cal2"
        AlgorithmGraphs.copyto_graph_input!(graph, :pupil_opd, permutedims(opd))
    else
        AlgorithmGraphs.copyto_graph_input!(graph, :dm_opd, opd)
    end
    step_graph!(graph)
    image = Array(graph_output(graph, :intensity))
    @assert all(isfinite, image) && minimum(image) >= 0
    return image
end

function observe(reg, command)
    s = reg.s
    s.name == "spiders" && @assert maximum(abs, command) <= 0.5
    opd = s.response.surface(command)
    fringed = frame(s, s.scc, opd)
    unfringed = frame(s, s.unfringed, opd)
    selected = vec(permutedims((fringed .- unfringed)))[vec(permutedims(reg.mask))]
    low = isnothing(s.llowfs) ? Float32[] : vec(permutedims(frame(s, s.llowfs, opd)))
    return vcat(low, selected)
end

function acquire(reg, modes)
    s = reg.s
    basis = mirror_basis(reg, modes)
    projection_error = relative(basis.commands[:, 1:8], archived(s, "command-projection"))
    pupil_error = relative(basis.pupil[:, 1:8], archived(s, "pupil-modes"))
    println(s.name, " projection ", projection_error, " pupil ", pupil_error)
    flush(stdout)
    @assert max(projection_error, pupil_error) < 1e-4
    zero_command = zeros(Float32, s.count)
    flat = observe(reg, zero_command)
    h = Float32(s.recipe["poke_m"])
    full = zeros(Float32, length(flat), modes)
    half = similar(full)
    for j in 1:modes
        for (step, out) in ((h, full), (h/2, half))
            plus = observe(reg, step .* basis.physical[:, j])
            minus = observe(reg, -step .* basis.physical[:, j])
            out[:, j] .= (plus .- minus) ./ (2step)
        end
        if j == 8
            for (prefix, out) in (("", full), ("half-", half))
                ref = archived(s, "scc-$(prefix)interaction-matrix")
                if !isnothing(s.llowfs)
                    ref = vcat(archived(s, "llowfs-$(prefix)interaction-matrix"), ref)
                end
                println(s.name, " ", prefix, "archive error ", relative(out[:, 1:8], ref))
                flush(stdout)
                @assert relative(out[:, 1:8], ref) < 0.05
            end
        end
        if j % 16 == 0
            println(s.name, " probes ", j, "/", modes)
            flush(stdout)
        end
    end
    @assert observe(reg, zero_command) == flat
    return (; basis..., full, half, flat)
end
