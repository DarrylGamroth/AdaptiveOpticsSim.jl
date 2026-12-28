using YAML

function temporal_mirror_file()
    return YAML.load_file(joinpath(@__DIR__, "..", "graph_files", "measured_deformable_mirror.yaml"))
end

function mirror_step_bytes(g)
    step_graph!(g)
    return @allocated step_graph!(g)
end

@testset "physical mirror response in a graph" begin
    graph = temporal_mirror_file()
    node = only(graph["nodes"])
    node["bindings"] = Dict("scale" => "gains", "map" => "pattern", "curve" => "table")
    spec = Dict{String,Any}(
        "frame_period_s" => 0.001, "ticks_per_frame" => 4,
        "natural_frequency_hz" => 40, "damping_ratio" => 0.7,
        "stroke" => Dict("commands" => [-1, 0, 1], "coefficients" => "curve"),
        "creep" => [Dict("time_constant_s" => 0.01, "fraction" => "scale")],
        "thermal" => Dict("time_constant_s" => 0.02, "power_weights" => 2,
            "opd_per_power" => "map"))
    node["config"]["temporal_response"] = spec
    influence = Float32[1 0; 0 2; 1 -1; 0 0]
    bindings = (pdm_command=Float32[0.5, -2], actuator_coordinates=zeros(Float32, 2, 2),
        influence_functions=influence, gains=[0.1, -0.2], pattern=[0.0 0.0; 0.0 1.0],
        table=[-1.0 -3; 0 0; 4 1])
    definition = load_algorithm_graph(graph; bindings)
    fill!(bindings.gains, 0) # Construction data must be snapshotted.
    g = prepare_algorithm_graph(definition)
    for frame in 1:3
        t = frame * 0.001
        # Saturation affects stroke, while heating follows the unclipped drive.
        position = [2, -3] .* (response_step_reference(t, 40, 0.7) .+
            [0.1, -0.2] .* (1 - exp(-t / 0.01)))
        expected = reshape(influence * position, 2, 2)
        expected[2, 2] = 2 * (0.5^2 + 2^2) * (1 - exp(-t / 0.02))
        fill!(graph_output(g, :surface_opd), NaN)
        step_graph!(g)
        @test graph_output(g, :surface_opd) ≈ expected rtol=2e-6
    end
    @test mirror_step_bytes(g) == 0
    reset_graph!(g)
    @test all(iszero, graph_output(g, :surface_opd))
    fill!(bindings.pdm_command, 0)
    step_graph!(g)
    @test all(iszero, graph_output(g, :surface_opd))
    @test_throws AlgorithmGraphError load_algorithm_graph(graph;
        bindings=merge(bindings, (; table=zeros(3, 3))))
    for (field, bad) in (("ticks_per_frame", 0), ("frame_period_s", -1), ("unknown", 1))
        invalid = deepcopy(graph)
        only(invalid["nodes"])["config"]["temporal_response"][field] = bad
        @test_throws AlgorithmGraphError load_algorithm_graph(invalid; bindings)
    end
    delete!(node["bindings"], "map")
    @test_throws AlgorithmGraphError load_algorithm_graph(graph; bindings)
end

@testset "active actuator order and inactive grid bias" begin
    graph = temporal_mirror_file()
    node = only(graph["nodes"])
    node["type"] = "grid_gaussian_deformable_mirror_surface_f32"
    config = node["config"]
    delete!(config, "influence_functions_schema")
    delete!(config, "actuator_coordinates_schema")
    merge!(config, Dict("actuator_axis_count" => 3, "resolution" => 8, "actuator_pitch" => 0.4,
        "influence_width" => 0.3, "actuator_grid_indices_schema" => "test.grid/1"))
    graph["parameters"] = [Dict("binding" => "indices", "destination" => "dm.actuator_grid_indices")]
    indices = Int32[8, 2]
    reference = load_algorithm_graph(graph; bindings=(; indices, pdm_command=Float32[3, -1]))
    static = prepare_algorithm_graph(reference)
    step_graph!(static)
    expected = copy(graph_output(static, :surface_opd))
    @test !iszero(expected)
    node["bindings"] = Dict("curve" => "table")
    config["temporal_response"] = Dict("frame_period_s" => 0.001, "shaping" => [1, 1],
        "stroke" => Dict("commands" => [-1, 0, 1], "coefficients" => "curve"))
    bindings = (; indices, pdm_command=Float32[1, -1], table=[-2.0 -3; 1 1; 5 2])
    g = prepare_algorithm_graph(load_algorithm_graph(graph; bindings))
    step_graph!(g)
    @test graph_output(g, :surface_opd) ≈ expected
    @test mirror_step_bytes(g) == 0

    # Select the first physical actuator, which maps to grid location 8.
    # Check one-tick scheduling against the full frame and static optics.
    node["bindings"] = Dict("pattern" => "shape")
    mode = Dict("shape" => "pattern", "natural_frequency_hz" => 100, "damping_ratio" => 1)
    config["temporal_response"] = Dict("frame_period_s" => 0.001,
        "ticks_per_frame" => 4, "settling_modes" => [mode])
    shaped = (; indices, pdm_command=Float32[3, -1], shape=[1.0, 0.0])
    definition = load_algorithm_graph(graph; bindings=shaped)
    full = prepare_algorithm_graph(definition)
    tick = AlgorithmGraphs.mirror_tick_node(only(definition.nodes))
    sampled = prepare_algorithm_graph(algorithm_graph((tick,); inputs=definition.inputs,
        outputs=definition.outputs, parameters=definition.parameters))
    for k in 1:4
        graph_input(static, :pdm_command)[1] = 3 * response_step_reference(k * 0.00025, 100, 1)
        step_graph!(static)
        step_graph!(sampled)
        @test graph_output(sampled, :surface_opd) ≈ graph_output(static, :surface_opd)
    end
    step_graph!(full)
    @test graph_output(sampled, :surface_opd) == graph_output(full, :surface_opd)
    @test mirror_step_bytes(sampled) == 0
end

@testset "coordinate Gaussian mirror history across command reversal" begin
    graph = temporal_mirror_file()
    node = only(graph["nodes"])
    node["type"] = "gaussian_deformable_mirror_surface_f32"
    config = node["config"]
    delete!(config, "influence_functions_schema")
    config["resolution"] = 8
    config["influence_width"] = 0.3
    pop!(graph["parameters"])
    bindings = (pdm_command=Float32[1, -2], actuator_coordinates=Float32[-0.2 0.3; 0.1 -0.2])
    static = prepare_algorithm_graph(load_algorithm_graph(graph; bindings))
    step_graph!(static)
    expected = copy(graph_output(static, :surface_opd))
    @test !iszero(expected)
    config["temporal_response"] = Dict("frame_period_s" => 0.001, "shaping" => [1, 3])
    g = prepare_algorithm_graph(load_algorithm_graph(graph; bindings))
    step_graph!(g)
    @test graph_output(g, :surface_opd) ≈ 0.25f0 .* expected
    graph_input(g, :pdm_command) .*= -1
    step_graph!(g)
    @test graph_output(g, :surface_opd) ≈ 0.5f0 .* expected
    reset_graph!(g)
    graph_input(g, :pdm_command) .= Float32[-1, 2]
    step_graph!(g)
    @test graph_output(g, :surface_opd) ≈ -0.25f0 .* expected
end

@testset "Molecular damping in a temporal mirror graph" begin
    graph = temporal_mirror_file()
    node = only(graph["nodes"])
    component = Dict("molar_mass_kg_mol"=>0.02897, "collision_diameter_m"=>3.7e-10,
        "mole_fraction"=>1)
    gas = Dict("model"=>"kinetic", "pressure_pa"=>10, "temperature_k"=>300,
        "components"=>[component])
    geometry = Dict("effective_mass_kg"=>1e-9, "normal_area_m2"=>2e-6,
        "characteristic_length_m"=>8e-6)
    spec = Dict("frame_period_s"=>0.001, "ticks_per_frame"=>2,
        "natural_frequency_hz"=>250, "damping_ratio"=>0.02,
        "gas"=>gas, "gas_geometry"=>geometry)
    node["config"]["temporal_response"] = spec
    bindings = (pdm_command=Float32[1, 1], actuator_coordinates=zeros(Float32, 2, 2),
        influence_functions=Float32[1 0; 0 2; 1 -1; 0 0])
    definition = load_algorithm_graph(graph; bindings)
    gas["pressure_pa"] = 0
    prepared = prepare_algorithm_graph(definition)
    step_graph!(prepared)
    speed = sqrt(8 * 8.31446261815324 * 300 / (π * 0.02897))
    ratio = 0.02 + 8e-5 * (1 + π/4) / (π * speed * 4π * 250 * 1e-9)
    value = response_step_reference(0.001, 250, ratio)
    @test graph_output(prepared, :surface_opd) ≈ [value 0; 2value 0] rtol=1e-6
    @test mirror_step_bytes(prepared) == 0
    gas["model"] = "unknown"
    @test_throws AlgorithmGraphError load_algorithm_graph(graph; bindings)
end

@testset "Reynolds film geometry is literal in a temporal mirror graph" begin
    graph = temporal_mirror_file()
    node = only(graph["nodes"])
    gas = Dict("model"=>"reynolds", "pressure_pa"=>101325, "temperature_k"=>293.15,
        "components"=>Dict("molar_mass_kg_mol"=>0.02897, "collision_diameter_m"=>3.8e-10,
            "mole_fraction"=>1, "dynamic_viscosity_pa_s"=>1.81e-5))
    geometry = Dict("effective_mass_kg"=>1e-7, "motion"=>"tilt",
        "gaps"=>Dict("length_m"=>5e-4, "width_m"=>5e-4, "gap_m"=>13e-6))
    node["config"]["temporal_response"] = Dict("frame_period_s"=>0.001, "ticks_per_frame"=>2,
        "natural_frequency_hz"=>250, "damping_ratio"=>0.02, "gas"=>gas, "gas_geometry"=>geometry)
    bindings = (pdm_command=Float32[1, 1], actuator_coordinates=zeros(Float32, 2, 2),
        influence_functions=Float32[1 0; 0 2; 1 -1; 0 0])
    definition = load_algorithm_graph(graph; bindings)
    gas["model"] = "reynolds_edge"
    gas["pressure_pa"] = 300
    edge = prepare_algorithm_graph(load_algorithm_graph(graph; bindings))
    step_graph!(edge)
    position = response_step_reference(0.001, 250, 0.02 + 0.006167512311)
    @test graph_output(edge, :surface_opd) ≈ [position 0; 2position 0] rtol=1e-6
    @test mirror_step_bytes(edge) == 0
    geometry["motion"] = "bend"
    @test_throws AlgorithmGraphError load_algorithm_graph(graph; bindings)
    prepared = prepare_algorithm_graph(definition)
    step_graph!(prepared)
    value = response_step_reference(0.001, 250, 0.02 + 0.07352321091)
    @test graph_output(prepared, :surface_opd) ≈ [value 0; 2value 0] rtol=1e-6
    @test mirror_step_bytes(prepared) == 0
end
