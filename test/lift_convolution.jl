# Independent three-tap-per-axis reference with reflection about the edge pixel.
# Use the unscaled weights so even the extreme cases have a well-conditioned oracle.
function lift_convolution_reference(image, weights)
    n = size(image, 1)
    reflect(i) = i == 0 ? 2 : i == n + 1 ? n - 1 : i
    kernel = Float64.(weights)
    kernel ./= sum(kernel)
    return [sum(kernel[u, v] * image[reflect(i + u - 2), reflect(j + v - 2)]
                for u in 1:3, v in 1:3) for i in 1:n, j in 1:n]
end

function test_lift_convolution(storage, backend)
    @testset "LiFT object convolution ($T)" for T in (Float32, Float64)
        src = Source(; band=:I, magnitude=0, T)
        tel = Telescope(; resolution=8, diameter=8, T, backend)
        basis = ones(T, 8, 8, 1)
        opd = zeros(T, 8, 8)
        cpu_tel = Telescope(; resolution=8, diameter=8, T)
        unblurred = prepare_lift_forward_model(cpu_tel, src, basis, opd;
            diversity_opd=opd, focal_resolution=8)
        image = copy(intensity_values(evaluate_lift_forward!(unblurred)))
        dense = T[1 0 0; 0 2 0; 0 0 1]
        separable = T[1 1 0; 2 2 0; 0 0 0]
        perturbed = copy(separable)
        perturbed[3, 3] = sqrt(eps(T)) / 2
        # Every entry stays finite even when the sum or its reciprocal overflows.
        scales = (one(T), T(1e-10), floatmax(T) / 2, nextfloat(zero(T)))
        # Wider input weights must be normalized before narrowing to the field.
        if T === Float32
            scales = (scales..., floatmax(Float64) / 2, nextfloat(0.0))
        end
        cases = ((dense, scales, WavefrontSensors.LiFTDenseObjectKernel),
            (separable, scales, WavefrontSensors.LiFTSeparableObjectKernel),
            (perturbed, (one(T),), WavefrontSensors.LiFTDenseObjectKernel))
        for (kernel, factors, representation) in cases
            expected = lift_convolution_reference(image, kernel)
            @testset "scale=$scale, $representation" for scale in factors
                forward = prepare_lift_forward_model(tel, src, storage(basis), storage(opd);
                    diversity_opd=storage(opd), focal_resolution=8,
                    object_kernel=storage(scale * kernel))
                @test forward.plan.object_kernel isa representation
                actual = Array(intensity_values(evaluate_lift_forward!(forward)))
                @test all(isfinite, actual)
                @test actual ≈ expected rtol=64eps(T)
                @test sum(Float64, actual) ≈ sum(expected) rtol=64eps(T)

                if isone(scale)
                    # Check DC gain and edge reflection independently of the FFT.
                    flat = storage(ones(T, 8, 8))
                    WavefrontSensors.maybe_object_convolve!(forward, flat)
                    @test Array(flat) ≈ ones(T, 8, 8) rtol=8eps(T)
                    impulse = zeros(T, 8, 8)
                    impulse[2, 7] = one(T)
                    filtered = storage(copy(impulse))
                    WavefrontSensors.maybe_object_convolve!(forward, filtered)
                    reference = lift_convolution_reference(impulse, kernel)
                    @test Array(filtered) ≈ reference rtol=8eps(T)
                end
            end
        end
    end
end
