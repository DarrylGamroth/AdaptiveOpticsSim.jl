using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.WavefrontSensors
using Test
const WFS = AdaptiveOpticsSim.WavefrontSensors
const B = AdaptiveOpticsSim.Backends
B.set_fft_provider_threads!(1)

# A second geometry with different sampling, modulation, separation and edge.
function check_window(backend)
    T = Float32
    tel = Telescope(resolution=48, diameter=T(4), T=T, backend=backend)
    pupil = PupilFunction(tel; T=T, backend=backend)
    copyto!(pupil.opd, [T(4e-8 * sinpi((i + 2j) / 48)) for i in 1:48, j in 1:48])
    source = Source(band=:custom, wavelength=T(0.8e-6), photon_irradiance=T(10), T=T)
    function rate(side, edge)
        front = withenv("PWFS_SIDE" => side) do
            WFS._prepare_pyramid(PyramidOpticalFrontEnd, tel, source, nothing;
                pupil_samples=12, n_pix_separation=8, n_pix_edge=edge,
                modulation=T(1), modulation_points=8, T=T, backend=backend)
        end
        output = photon_rate_map(front, pupil)
        plan = prepare_wfs_optics(front, pupil, output)
        fill!(output.values, T(NaN))
        form_wfs_optical_products!(output, pupil, plan)
        return Array(output.values)
    end
    large = rate(nothing, 6)
    small = rate("176", 4)
    @test size(large) == (44, 44)
    @test size(small) == (40, 40)
    @test small ≈ large[3:42, 3:42] rtol=3e-5
    @test_throws ArgumentError rate("158", 4)
    @test_throws ArgumentError rate("161", 4)
    return small
end

using CUDA
CUDA.allowscalar(false)
@testset "Fixed detector window" begin
    @test check_window(B.CPUBackend()) ≈ check_window(B.CUDABackend()) rtol=3e-5
end
