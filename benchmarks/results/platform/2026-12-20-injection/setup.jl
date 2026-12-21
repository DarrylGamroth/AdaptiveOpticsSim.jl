using FFTW, LinearAlgebra
FFTW.set_num_threads(1)
BLAS.set_num_threads(1)
include("../2026-12-17-modal-calibration/optical.jl")
include("../2026-12-17-modal-calibration/upstream.jl")
include("../2026-12-17-residual-calibration/tracks.jl")
include("../2026-12-17-modal-calibration/common.jl")
include("../2026-12-17-paired-ncpa/input.jl")
include("../2026-12-18-nuisance-fit/fit.jl")

function upstream(root)
    source = IC.load_simulation(joinpath(root, "gpi2/generated/simulation.yaml"))
    settings = IC.settings(source, Dict())
    response = IC.prepare_mirror_response(source, settings, "tweeter";
        target=B.HostComputeDevice(), simulation_graph="calibration")
    flat = copy(response.surface(zeros(Float32,
        length(graph_input(response.mirror_graph, :command)))))
    field(kind) = IC.binding_values(source, settings,
        Dict("kind" => kind, "resolution" => "pupil_resolution", "type" => "Float32"))
    return (; s=(; flat, response), support=field("pupil_support") .!= 0,
        amplitude=Float64.(permutedims(field("pupil_amplitude"))))
end

function pupils(root, reg, folder)
    ctrl = controller(root)
    map(109:110) do seed
        x = only(fast_track(root, reg, ctrl, B.HostComputeDevice(),
            StreamGraphExecution(), seed, 1, folder))
        Float64.(x)
    end
end
