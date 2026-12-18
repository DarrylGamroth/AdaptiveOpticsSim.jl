import FFTW

# The exact forward/backward transform pair is identity. Evaluate energy
# and complex error in Float64 without materializing large Float64 grids.
energy(z) = abs2(Float64(real(z))) + abs2(Float64(imag(z)))

function fft_probe(io, device, n)
    initial = randn(Xoshiro(414), ComplexF32, n, n)
    x = device(initial)
    forward = FFTW.plan_fft!(x, (1, 2))
    backward = FFTW.plan_bfft!(x, (1, 2))
    copyto!(x, initial)
    reference = sum(energy, initial)
    for repeat in 1:24
        forward * x
        x .*= inv(Float32(n))
        backward * x
        x .*= inv(Float32(n))
        repeat in (1, 8, 24) || continue
        y = Array(x)
        drift = sum(energy, y) / reference - 1
        err = sqrt(sum(i -> energy(y[i] - initial[i]), eachindex(y)) / reference)
        println(io, join((n, repeat, drift, err), ','))
        flush(io)
        @assert 0 < err < 1e-4
    end
end

function fft_probes(folder, device, label)
    open(joinpath(folder, "fft-$label.csv"), "w") do io
        println(io, "size,pairs,energy_drift,complex_error")
        for n in (3072, 4096)
            fft_probe(io, device, n)
            GC.gc()
        end
    end
end
