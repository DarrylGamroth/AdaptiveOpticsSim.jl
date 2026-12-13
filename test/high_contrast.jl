using Test, LinearAlgebra, TOML, AdaptiveOpticsSim, AdaptiveOpticsSim.Optics

function sampled_pupil(a; pitch=(0.003, 0.002), wavelength=650e-9,
        origin=Optics.centered_grid_origin(size(a), pitch))
    md = OpticalPlaneMetadata(PupilPlane(), a; coordinate_domain=MetricCoordinates(),
        sampling=pitch, origin, spectral=MonochromaticChannel(wavelength),
        normalization=DimensionlessNormalization(), spatial_measure=CellIntegratedMeasure(),
        coherence=CoherentFieldCombination())
    return ElectricField(md, a)
end

function test_sampled_fourier(storage)
    @testset "Sampled Fourier $T, $n" for T in (Float32, Float64), n in (5, 6)
        tol = T == Float32 ? 3e-5 : 2e-12
        λ = n == 5 ? 820e-9 : 640e-9
        dx, dy = 0.003, 0.002
        # Unequal lengths, an off-axis phase ramp, and noncentral input origin.
        a = Complex{T}[cis(0.15i - 0.33j) * (i+j^2) / 40 for i in 1:n, j in 1:4]
        origin = (-2dx, -1.5dy)
        f = sampled_pupil(storage(a); origin, wavelength=λ)
        for (dims, pitch, ctr) in (((n, 4), (λ/(n*dx), λ/(4dy)), (0., 0.)),
                                   ((3, 7), (λ/(8dx), λ/(12dy)), (1.2e-5, -3e-6)))
            p = Optics.MatrixFourierPlan(f; dimensions=dims, sampling=pitch, center=ctr)
            model = Optics.MatrixFourierPropagation(f, p)
            y = ElectricField(f, model)
            Optics.propagate!(y, f, model)
            out = Array(y.values)
            θ(k,d) = ctr[d] + (k - (dims[d]+1)/2) * pitch[d]
            ref = [sqrt(dx*dy*prod(pitch))/λ * sum(a[i,j] *
                cis(-2π/λ * ((i-3)*dx*θ(u,1) + (j-2.5)*dy*θ(v,2)))
                for i in 1:n, j in 1:4) for u in 1:dims[1], v in 1:dims[2]]
            @test norm(out - ref) ≤ tol*norm(a)
            if dims == size(a)
                @test norm(out) ≈ norm(a) rtol=tol
                back = ElectricField(y, model')
                Optics.propagate!(back, y, model')
                @test Array(back.values) ≈ a rtol=tol
            end
            probe = Complex{T}[cis(0.55u + 0.21v) for u in 1:dims[1], v in 1:dims[2]]
            copyto!(y.values, probe)
            back = ElectricField(y, model')
            Optics.propagate!(back, y, model')
            @test dot(out, probe) ≈ dot(a, Array(back.values)) atol=tol*norm(a)*norm(probe)
            train = prepare_optical_train(f, p)
            Optics.propagate!(y, f, train)
            @test Array(y.values) ≈ out rtol=tol
            @test_throws InvalidConfiguration Optics.propagate!(y, y, model)
        end
    end
end
