module AdaptiveOpticsSimYAMLExt

import AdaptiveOpticsSim.AlgorithmGraphs: AlgorithmGraphError, _read_algorithm_graph
import YAML
using PrecompileTools: @compile_workload

function _strict_mapping(constructor, node, failure)
    # YAML.jl skips its duplicate check for merged mappings. Check explicit
    # keys before flattening so aliases can still supply defaults and overrides.
    explicit_keys = Set{String}()
    for (key_node, _) in node.value
        key_node.tag == "tag:yaml.org,2002:merge" && continue
        key = YAML.construct_object(constructor, key_node)
        key isa String || throw(failure("YAML mapping keys must be strings"))
        key in explicit_keys && throw(failure(
            "duplicate YAML mapping key '$key'",
        ))
        push!(explicit_keys, key)
    end
    return YAML.construct_mapping(
        Dict{String,Any},
        constructor,
        node;
        strict_unique_keys=true,
    )
end

_read_strict_yaml(path, failure) = open(io -> _read_strict_yaml(io, failure), path)

function _read_strict_yaml(io::IO, failure)
    constructors = Dict("tag:yaml.org,2002:map" =>
        (constructor, node) -> _strict_mapping(constructor, node, failure))
    documents = collect(YAML.load_all(io, constructors))
    length(documents) == 1 || throw(failure(
        "expected exactly one YAML document, got $(length(documents))",
    ))
    return only(documents)
end

_read_algorithm_graph(path::AbstractString) = _read_strict_yaml(path, AlgorithmGraphError)

include("zemax_preparation.jl")
include("zemax_components.jl")

@compile_workload begin
    let input = IOBuffer("schema_version: 1\nnodes: [{name: lens, focal_length_m: 0.1}]")
        mapping = typeof(_read_strict_yaml(input, AlgorithmGraphError))
        # Both calls require real files. Compile their decoded YAML signatures
        # without opening a prescription or generating optical assets.
        precompile(Zemax.validate_provenance, (String, mapping))
        precompile(component_preparation_inputs,
            (typeof(identity), String, String, String, mapping, mapping, Bool))
    end
end

end
