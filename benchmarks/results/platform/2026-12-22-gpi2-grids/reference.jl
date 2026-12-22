using FFTW, LinearAlgebra, Serialization

# One axis of exp(-i a (|ωx| + |ωy|)), with a = 240 native samples.
# For an even grid each half of the spectrum is a geometric midpoint sum.
# At infinite padding it becomes an integral over [0, π].
function half_axis(k, side)
    k == 0 && return 0.5 + 0im
    iseven(k) && return 0.0im
    return isinf(side) ? -im / (π * k) : -im / (side * sinpi(k / side))
end

impulse(d, side) = half_axis(240 - d, side) + half_axis(240 + d, side)

function check_impulse()
    for side in (960, 1000, 1024)
        ω = π .* ((1:2:(2side - 1)) ./ side .- 1)
        for d in (-599, -241, -240, 0, 239, 240, 599)
            direct = sum(cis.(d .* ω .- 240 .* abs.(ω))) / side
            @assert abs(direct - impulse(d, side)) < 1e-12
            @assert abs(impulse(d, 10^8) - impulse(d, Inf)) < 1e-12
        end
    end
end

function propagate(inputs, side)
    # A 240-wide input and 960-wide readout need lags -599:599.
    # Use a 1200-point cyclic convolution to evaluate precisely those lags.
    h = zeros(ComplexF64, 1200)
    for d in -599:599
        h[mod1(d + 1, 1200)] = impulse(d, side)
    end
    spectrum = fft(h)
    transfer = spectrum .* transpose(spectrum)
    work = zeros(ComplexF64, 1200, 1200)
    forward = plan_fft!(work)
    inverse = plan_ifft!(work)
    x = π .* ((1:240) .- 120.5) ./ 120
    amplitude = inputs.scale .* inputs.amplitude
    return map(inputs.fields) do opd
        pupil = amplitude .* cispi.(2 .* Float64.(opd) ./ inputs.wavelength)
        intensity = zeros(960, 960)
        for point in 0:23
            s, c = sincospi(point / 12)
            tilt = cis.(3s .* x) .* transpose(cis.(3c .* x))
            fill!(work, 0)
            work[481:720, 481:720] .= pupil .* tilt
            forward * work
            work .*= transfer
            inverse * work
            @views intensity .+= abs2.(work[121:1080, 121:1080])
        end
        return dropdims(sum(reshape(intensity, 4, 240, 4, 240); dims=(1, 3));
            dims=(1, 3)) ./ 24
    end
end

FFTW.set_num_threads(1)
check_impulse()
inputs = deserialize(joinpath(ARGS[1], "inputs"))
for side in (960, 1000, 1024, Inf)
    rates = propagate(inputs, side)
    serialize(joinpath(ARGS[1], "reference-$side"), rates)
    if isfinite(side)
        actual = deserialize(joinpath(ARGS[1], "cpu-$side"))
        errors = map((a, b) -> norm(a - b) / norm(b), actual, rates)
        @show side errors
        flush(stdout)
        @assert maximum(errors) < 3e-5
    end
end
