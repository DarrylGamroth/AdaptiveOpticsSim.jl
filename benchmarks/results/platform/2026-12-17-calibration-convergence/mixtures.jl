# Unlike the original three shapes, these randomized in-band mixtures
# have fixed *pupil* RMS. Use the measured response to set that RMS.
function stress(reg, data, sizes, folder; fit=reconstructors, samples=16,
        seed=16122026, amplitudes=(0.625, 2.5))
    s = reg.s
    open(joinpath(folder, "$(s.name)-stress.csv"), "w") do io
        println(io, "instrument,modes,amplitude_nm,trial,error,pupil_ratio,peak_command")
        for k in sizes
            arms = fit(s, data, k)
            rng = Xoshiro(seed)
            for trial in 1:samples
                a = randn(rng, size(data.commands, 2))[1:k]
                a ./= pupil_rms(reg, physical(reg, data, a))
                for amplitude in amplitudes
                    input = a .* amplitude
                    command = physical(reg, data, input)
                    y = observe(reg, command) - data.flat
                    estimate = correction(arms, y, k)
                    ratio = pupil_rms(reg, physical(reg, data, input - estimate)) / amplitude
                    println(io, join((s.name, k, amplitude, trial, relative(estimate, input),
                        ratio, maximum(abs, command)), ','))
                end
            end
            flush(io)
        end
    end
end
