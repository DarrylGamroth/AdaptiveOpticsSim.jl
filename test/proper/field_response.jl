import AdaptiveOpticsSim.Optics as HCIOptics
import Proper
using LinearAlgebra: norm

function test_proper_response(storage)
    O = HCIOptics
    @testset "Proper plane sensitivity $T" for T in (Float64, Float32), n in (7, 8)
        tol = T == Float32 ? 3e-5 : 2e-12
        λ, dx, z = T(740e-9), T(1e-4), T(0.035)
        values = storage(Complex{T}[cis(0.15i - 0.33j) for i in 1:n, j in 1:n])
        md = O.OpticalPlaneMetadata(O.PupilPlane(), values;
            coordinate_domain=O.MetricCoordinates(), sampling=(dx,dx),
            spectral=O.MonochromaticChannel(λ), normalization=O.DimensionlessNormalization(),
            spatial_measure=O.CellIntegratedMeasure(), coherence=O.CoherentFieldCombination())
        f = O.ElectricField(md, values)
        ctx = Proper.RunContext(Proper.WaveFront(copy(values), λ, dx, zero(T), one(T)))
        native = O.prepare_field_response(f, O.FresnelPropagation(f; distance_m=z), O.OPDPerturbation)
        proper = O.prepare_field_response(f, ctx, O.OPDPerturbation; distance_m=z)
        scratch = Proper.fft_workspace(ctx).scratch
        @test_throws AdaptiveOpticsSim.InvalidConfiguration O.prepare_field_response(
            O.ElectricField(md, scratch), ctx, O.OPDPerturbation; distance_m=z)
        if !(values isa Array)
            host = Proper.RunContext(Proper.WaveFront(Array(values), λ, dx, zero(T), one(T)))
            @test_throws AdaptiveOpticsSim.InvalidConfiguration O.prepare_field_response(
                f, host, O.OPDPerturbation; distance_m=z)
        end
        m = storage(T[cospi(i/n) - j/n for i in 1:n*n, j in 1:2])
        a, b = O.linearize(native, m), O.linearize(proper, m)
        out = O.ElectricField(proper)
        O.field_response!(out, proper, reshape(view(m,:,1), n, n))
        @test vec(Array(out.values)) ≈ Array(a.response)[:,1] rtol=tol
        @test a.reference.metadata == b.reference.metadata
        @test Array(a.reference.values) ≈ Array(b.reference.values) rtol=tol
        @test Array(a.response) ≈ Array(b.response) rtol=tol
    end
end
