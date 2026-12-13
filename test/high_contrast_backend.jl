# Run in a CUDA or AMDGPU project with Proper loaded for the planar extension.
using AdaptiveOpticsSim, AdaptiveOpticsSim.Backends, AdaptiveOpticsSim.Optics
using LinearAlgebra, Statistics, Test, TOML
include("vector_fiber_backend.jl")
include("high_contrast.jl")
include("coronagraphy.jl")
include("proper/field_response.jl")

function streamed_actuators(storage)
    @testset "Gaussian actuator directions ($T)" for T in (Float64, Float32)
        a = storage(ones(Complex{T},8,8))
        pitch = T(1.6) / 8
        plane = sampled_pupil(a; pitch=(pitch,pitch))
        dm = DeformableMirror(Telescope(; resolution=8, diameter=1.6, T,
            backend=Backends.backend(a)); n_act=3, influence_width=0.35, T)
        owner = Optics.prepare_field_response(plane, FraunhoferPropagation(plane),
            Optics.OPDPerturbation)
        r = Optics.linearize(owner, dm)
        cmd = storage(T.(sin.(1:n_actuators(dm)) .* 1e-10))
        set_command!(dm, cmd)
        update_surface!(dm)
        actual = Optics.field_response!(ElectricField(owner), owner, surface_opd(dm))
        @test Array(r.response) * Array(cmd) ≈ vec(Array(actual.values)) rtol=(T == Float32 ? 3e-5 : 2e-12)
        @test Backends.compute_device(r.response) == Backends.compute_device(a)
    end
end

@testset "High-contrast optics ($selected_backend)" begin
    dev = Backends.compute_device(to_device(zeros(1)))
    test_sampled_fourier(to_device)
    test_fourier_sampling(to_device)
    test_field_response(to_device)
    test_proper_response(to_device)
    streamed_actuators(to_device)
    test_coronagraphy_core(dev)
    test_coronagraph_hcipy(dev)
    test_multiscale_coronagraphy(dev)
    test_extended_coronagraph_source(dev)
end


if selected_backend == "cuda"
    include("cuda/optical_projections.jl")
end
