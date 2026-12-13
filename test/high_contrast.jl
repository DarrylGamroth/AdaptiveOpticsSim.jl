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
                alias = ElectricField(plane_metadata(f), model.workspace)
                @test_throws InvalidConfiguration Optics.propagate!(y, alias, model)
                @test_throws InvalidConfiguration Optics.propagate!(model.workspace, f, model)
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

function hci_fixture(storage, T, λ)
    a = Complex{T}[(1 + 0.1x) * cis(0.33x - 0.27y) for x in -2:2, y in -1.5:1.5]
    m = T[x/2 - y/3 for x in -2:2, y in -1.5:1.5]
    f = sampled_pupil(storage(a); wavelength=λ)
    p = Optics.MatrixFourierPlan(f; dimensions=(3, 6),
        sampling=(2.3e-5, 4.1e-5), center=(1.1e-5, -3.3e-6))
    return f, Optics.MatrixFourierPropagation(f, p), a, m
end

function test_field_response(storage)
    refs = TOML.parsefile(joinpath(@__DIR__, "reference_propagation", "field_response.toml"))
    @testset "HCIPy complex tangents $T" for T in (Float32, Float64), c in refs["cases"]
        tol = T == Float32 ? 3e-5 : 2e-12
        ref(k) = complex.(c[k*"_real"], c[k*"_imag"])
        f, model, a, m = hci_fixture(storage, T, c["wavelength"])
        for (kind, key, scale) in ((Optics.PhasePerturbation,"phase",1),
                (Optics.FractionalAmplitude,"amplitude",1), (Optics.AdditiveField,"field",1),
                (Optics.OPDPerturbation,"opd",1), (Optics.SurfaceDisplacement,"opd",2))
            owner = Optics.prepare_field_response(f, model, kind)
            d = kind == Optics.AdditiveField ? m .* Complex{T}(1,0.4) : m
            modes = storage(hcat(vec(d), -2vec(d)))
            @test_throws InvalidConfiguration Optics.linearize(owner, modes; max_bytes=1)
            r = Optics.linearize(owner, modes)
            g = scale * ref(key)
            @test vec(Array(r.reference.values)) ≈ ref("reference") rtol=tol
            @test Array(r.response) ≈ hcat(g, -2g) rtol=tol
            J = similar(r.response, T)
            Optics.intensity_jacobian!(J, r)
            j = 2real.(conj.(ref("reference")) .* g)
            @test Array(J) ≈ hcat(j,-2j) rtol=tol
            out = ElectricField(f, model)
            Optics.field_response!(out, owner, storage(d))
            @test vec(Array(out.values)) ≈ g rtol=tol
            @test_throws InvalidConfiguration Optics.field_response!(owner.reference, owner, storage(d))
        end
    end
end

function test_nonlinear_response()
    @testset "Held-out nonlinear propagation and phase push-pull" begin
        f, model, a, m = hci_fixture(Array, Float64, 650e-9)
        owner = Optics.prepare_field_response(f, model, Optics.PhasePerturbation)
        r = Optics.linearize(owner, reshape(m,:,1))
        G = vec(r.response)
        E = vec(r.reference.values)
        J = vec(Optics.intensity_jacobian!(similar(r.response, Float64), r))
        function wave(h)
            f.values .= a .* cis.(h .* m)
            return vec(Optics.propagate!(ElectricField(f, model), f, model).values)
        end
        errors = map((0.04, 0.02, 0.01)) do h
            y, z = wave(h), wave(-h)
            [norm(y-E-h*G), norm(abs2.(y)-abs2.(E)-h*J), norm((y-z)/(2h)-G)]
        end
        for k in 2:3
            @test all(3.7 .< errors[k-1]./errors[k] .< 4.3)
        end
        # Nonzero diffracted first order at a dark Fourier bin.
        n = 7
        a0 = sampled_pupil(ones(ComplexF64, n,n); pitch=(0.001,0.001))
        focus = FraunhoferPropagation(a0)
        mode = [cospi(2i/n) for i in 1:n, _ in 1:n]
        o = Optics.prepare_field_response(a0, focus, Optics.PhasePerturbation)
        z = Optics.linearize(o, reshape(mode,:,1))
        k = LinearIndices(a0.values)[5,4]
        J0 = Optics.intensity_jacobian!(zeros(n*n,1), z)
        @test abs(J0[k]) < 1e-12
        @test abs(z.response[k]) ≈ n/2
        a0.values .= cis.(1e-4 .* mode)
        out = Optics.propagate!(ElectricField(a0, focus), a0, focus)
        @test abs2(out.values[k]) ≈ 1e-8abs2(z.response[k]) rtol=1e-7

        tel = Telescope(resolution=8, diameter=1.6, central_obstruction=0.0)
        dm = DeformableMirror(tel; n_act=3, influence_width=0.35)
        pupil = sampled_pupil(ones(ComplexF64,8,8); pitch=(0.2,0.2))
        stage = FraunhoferPropagation(pupil)
        deriv = Optics.prepare_field_response(pupil, stage, Optics.OPDPerturbation)
        dm_response = Optics.linearize(deriv, dm)
        cmd = sin.(1:n_actuators(dm)) .* 1e-10
        set_command!(dm, cmd)
        update_surface!(dm)
        pred = dm_response.response * cmd
        measured = ElectricField(pupil, stage)
        Optics.field_response!(measured, deriv, surface_opd(dm))
        @test vec(measured.values) ≈ pred rtol=2e-12
        @test_throws InvalidConfiguration Optics.linearize(
            Optics.prepare_field_response(pupil, stage, Optics.SurfaceDisplacement), dm)
    end
end

function contrast_map(a, λ=650e-9; pitch=(1.,1.), sign=1)
    md = OpticalPlaneMetadata(FocalPlane(), a; coordinate_domain=AngularCoordinates(),
        sampling=pitch, spectral=MonochromaticChannel(λ), normalization=DimensionlessNormalization(),
        orientation=Optics.PlaneAxisOrientation((:x,:y), (sign,1)),
        spatial_measure=CellIntegratedMeasure(), coherence=IncoherentIntensityAddition())
    return IntensityMap(md, a)
end

function test_fourier_sampling(storage)
    λ = 650e-9
    function sample(a, dx, origin, dims, center)
        f = sampled_pupil(storage(a); pitch=(dx,dx), origin, wavelength=λ)
        p = Optics.MatrixFourierPlan(f; dimensions=dims, sampling=(λ,λ), center)
        model = Optics.MatrixFourierPropagation(f,p)
        return Array(Optics.propagate!(ElectricField(f,model), f, model).values)
    end
    @testset "Monochromatic square aperture and fixed padding origin" begin
        # Unit square with unit density. Per-cell amplitudes scale as dx.
        # Composite midpoint integration should converge quadratically.
        center = (0.37λ, -0.2λ)
        exact = sinc(0.37)*sinc(0.2)
        errors = map((8,16,32)) do n
            dx = 1/n
            a = fill(ComplexF64(dx),n,n)
            origin = (dx/2-0.5,dx/2-0.5)
            abs(only(sample(a,dx,origin,(1,1),center))-exact)
        end
        @test all(3.95 .< errors[1:2]./errors[2:3] .< 4.05)
        a = ComplexF64[cis(0.2i-0.4j) for i in 1:5, j in 1:5]
        padded = zeros(ComplexF64,8,8)
        padded[2:6,2:6] .= a
        output(origin) = sample(padded,0.2,origin,(4,3),center)
        original = sample(a,0.2,(-0.4,-0.4),(4,3),center)
        @test output((-0.6,-0.6)) ≈ original rtol=2e-12
        @test norm(output((-0.7,-0.7))-original) > 0.1norm(original)
    end
end
