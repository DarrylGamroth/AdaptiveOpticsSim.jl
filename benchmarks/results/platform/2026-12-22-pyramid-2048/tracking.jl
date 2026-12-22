import CUDA, MathDx
import AdaptiveOpticsSim as AOS

const simulations = abspath(only(ARGS))
include(joinpath(simulations, "tools/scao/reconstruction/model.jl"))
include(joinpath(simulations, "tools/scao/reconstruction/validate.jl"))

const Provider = Base.get_extension(AOS, :AdaptiveOpticsSimCUDAExt)

function compare_tracking()
    CUDA.allowscalar(false)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(1)
    c = experiment_case(joinpath(simulations, "starlite-elt-scao/simulation/spectra.yaml"))
    camera() = prepare_camera(c, B.CUDABackend(), CUDA.CuArray)
    candidate = camera()
    # The graph tuner's empty request builds every key with its native layout.
    reference = Provider._build_fft_graph(camera, Provider._LayoutMap()).owner
    optics = (reference, candidate)
    storage = map(optics) do o
        WFS._pyramid_batch_storage(o.camera.prepared.workspace.modulation_batch)
    end
    @show storage
    @assert storage[1].layout == :native && storage[1].batch_size == 8
    @assert storage[2].layout == :cufftdx && storage[2].batch_size == 4
    factors = response(c, reference.camera, 1)
    solvers = map(optics) do o
        prepare_solver(c, factors, CUDA.CuArray, o; damping=0.001f0, rtol=1f-3)
    end
    state = SCAO.atmosphere(c.tel, c.spec["atmosphere"], 92102)
    for k in 1:4
        phase = SCAO.snapshot!(state, 0.012 + 0.0001k, c.w)
        residual = Float32.(phase - SCAO.fit_surface!(c.m, phase))
        a = Array(exposure!(reference, residual))
        b = Array(exposure!(candidate, residual))
        error = norm(a - b) / norm(a)
        @show error
        @assert error < 3e-5
    end
    for (order, seed) in enumerate(c.spec["seeds"][2:end])
        rows = map(isodd(order) ? (1, 2) : (2, 1)) do i
            result = tracking(c, optics[i], solvers[i], seed, nothing)
            @show seed i result
            return result
        end
        @assert abs(rows[1].closed - rows[2].closed) < 0.1
        @assert rows[1].held == rows[2].held
    end
end

compare_tracking()
