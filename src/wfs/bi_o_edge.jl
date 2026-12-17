#
# Bi-O-edge wavefront sensing
#
# This file is intentionally kept as a small entry point. Implementation is
# split across the include files below by responsibility.
#

include("bi_o_edge/setup.jl")
include("bi_o_edge/optics.jl")
include("bi_o_edge/stages.jl")

@inline supports_sensor_preparation(::BiOEdgeWFS, ::AbstractSource) = true
@inline supports_sensor_preparation(::BiOEdgeWFS, ::Asterism) = true
@inline supports_detector_output(::BiOEdgeWFS, ::AbstractDetector) = true
@inline supports_stacked_sources(::BiOEdgeWFS, ::Asterism) = true
@inline supports_grouped_execution(::BiOEdgeWFS, ::Asterism) = true

@inline function prepare_sensor!(wfs::BiOEdgeWFS,
    pupil::PupilFunction, ::AbstractSource)
    prepare_bi_o_edge_sampling!(wfs, pupil)
    return wfs
end

@inline function prepare_sensor!(wfs::BiOEdgeWFS,
    pupil::PupilFunction, ast::Asterism)
    prepare_bi_o_edge_sampling!(wfs, pupil)
    ensure_bi_o_edge_asterism_stack!(wfs, length(ast.sources))
    return wfs
end

function prepare_sensor!(wfs::BiOEdgeWFS, pupil::PupilFunction, src::LGSSource)
    prepare_bi_o_edge_sampling!(wfs, pupil)
    _bi_o_edge_profile(wfs, pupil, src)
    return wfs
end
