const RESPONSES = (:current, :lagged, :other, :flat)
const LEVELS = (:clean, :example, :nominal, :bright)

function expected_terms(branch)
    # Independent truth, with columns for DC, sine and cosine (nm).
    return branch == :low ? [0.10 0 0; 0 -0.10 0] : [-0.10 0 0; 0 0 0.10]
end

function estimates(device, K, Y)
    x = Float64.(Array(transpose(device(K)) * device(Y)))
    reference = transpose(Float64.(K)) * Float64.(Y)
    err = relative(x, reference)
    @assert isfinite(err) && err < 1e-3
    return x, err
end

function score_estimates(io, ids, x, target, arithmetic)
    for j in 1:2
        coeff = x[j:2:6, :]
        rms = sqrt(sum(abs2, coeff .- target[j, :]) / size(x, 2))
        row = (ids..., j, vec(mean(coeff; dims=2))..., rms, rms / 0.10, arithmetic)
        println(io, join(row, ','))
    end
end

function recover(device, label, scratch, folder)
    open(joinpath(folder, "recovery-$label.csv"), "w") do io
        println(io, "seed,camera,response,level,kind,mode,dc_nm,sin_nm,cos_nm,rms_nm,relative,arithmetic")
        for seed in SKY_SEEDS, branch in (:low, :scc)
            prefix = joinpath(scratch, "$seed-$branch")
            target = expected_terms(branch)
            for level in LEVELS
                Y = deserialize("$prefix-$level.bin")
                for policy in RESPONSES
                    K = deserialize("$prefix-$policy.bin")
                    x, err = estimates(device, K, Y)
                    ids = (seed, branch, policy, level)
                    if level == :clean
                        score_estimates(io, (ids..., :signal), x, target, err)
                    else
                        score_estimates(io, (ids..., :signal), x[:, 1:TRIALS], target, err)
                        score_estimates(io, (ids..., :null), x[:, TRIALS+1:end], zero(target), err)
                    end
                end
                flush(io)
                GC.gc()
            end
            println("scored ", label, " ", seed, " ", branch)
            flush(stdout)
        end
    end
end

function native_parity(scratch, folder)
    open(joinpath(folder, "native.csv"), "w") do io
        println(io, "camera,backend,image_error,flux_error,difference_error,derivative_error")
        for arm in (:low, :f, :u)
            x = deserialize(block_path(scratch, first(SKY_SEEDS), first(STARTS), arm))
            cpu = deserialize(joinpath(scratch, "cpu-$arm.bin"))
            cu = (; base=first(x.base), signal=first(x.signal),
                derivative=x.derivatives[:, cpu.j, LAG+1])
            amd = deserialize(joinpath(scratch, "amd-$arm.bin"))
            for (label, v) in pairs((; cu, amd))
                image = maximum(relative(Float64.(v[k]), Float64.(cpu[k])) for k in (:base, :signal))
                flux = maximum(relative(sum(Float64, v[k]), sum(Float64, cpu[k])) for k in (:base, :signal))
                delta(y) = Float64.(y.signal) - y.base
                difference = relative(delta(v), delta(cpu))
                derivative = relative(Float64.(v.derivative), Float64.(cpu.derivative))
                println(io, join((arm, label, image, flux, difference, derivative), ','))
                @assert max(image, flux) < 1e-4
                @assert max(difference, derivative) < 0.01
            end
        end
    end
end
