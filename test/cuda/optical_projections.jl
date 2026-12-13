# The optics assembly and compilation are outside the repeated execution budget.
function check_warmed_projection(f)
    f()
    f()
    @test @allocated(f()) == 0
    @test CUDA.@allocated(f()) == 0
end

@testset "Prepared complex projections ($T)" for T in (Float32, Float64)
    a = CUDA.ones(Complex{T},64,64)
    pitch = 650e-9/0.064
    f = sampled_pupil(a; pitch=(0.001,0.001))
    plan = Optics.MatrixFourierPlan(f; dimensions=(16,16), sampling=(pitch,pitch))
    model = Optics.MatrixFourierPropagation(f,plan)
    focal = ElectricField(f,model)
    inverse = model'
    pupil = ElectricField(focal,inverse)
    fiber = prepare_fiber_coupling(focal,GaussianFiberMode(1e-5); focal_length_m=1.)
    check_warmed_projection(() -> propagate!(focal,f,model))
    check_warmed_projection(() -> propagate!(pupil,focal,inverse))
    check_warmed_projection(() -> couple!(fiber))

    # A stepped input or output requires the generic array implementation.
    src = CUDA.zeros(Complex{T},128,64)
    dst = CUDA.zeros(Complex{T},32,16)
    odd = view(src,1:2:127,:)
    copyto!(odd,a)
    other = ElectricField(plane_metadata(f),odd)
    propagate!(view(dst,1:2:31,:),other,model)
    @test Array(dst)[1:2:end,:] ≈ Array(field_values(focal)) rtol=(T == Float32 ? 3e-5 : 2e-12)
    @test all(iszero,Array(dst)[2:2:end,:])
end
