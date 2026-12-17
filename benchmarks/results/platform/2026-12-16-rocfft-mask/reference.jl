# CPU oracle uses untransposed, normalized 2-D transforms and explicitly
# padded fields. Only one plane at a time needs ComplexF64 scratch.
function errors(x, fields, image)
    n, width = size(image, 1), size(x.pupil, 1)
    offset = (n - width) ÷ 2
    pupil = offset .+ (1:width)
    expected = zeros(Float64, n, n)
    plane = zeros(ComplexF64, n, n)
    forward = plan_fft!(plane)
    backward = plan_ifft!(plane)
    field_error = 0.0
    for k in axes(fields, 3)
        fill!(plane, 0)
        for j in 1:width, i in 1:width
            a, b = pupil[i], pupil[j]
            plane[a, b] = ComplexF64(x.pupil[i, j]) * x.weights[k] *
                x.phases[1][i, k] * x.phases[2][j, k] * x.phasor[a, b]
        end
        forward * plane
        plane .*= x.mask
        backward * plane
        expected .+= abs2.(plane)
        actual = view(fields, :, :, k)
        field_error = max(field_error, norm(actual ./ Float64(n^2) .- plane) / norm(plane))
    end
    return (field_error, norm(image - expected) / norm(expected),
        abs(sum(Float64, image) / sum(expected) - 1))
end
