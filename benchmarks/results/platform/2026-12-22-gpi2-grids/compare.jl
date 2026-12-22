using LinearAlgebra, Serialization

read_rates(name) = map(x -> Float64.(x), deserialize(joinpath(ARGS[1], name)))
relative_error(a, b) = norm(a - b) / norm(b)
response(rates, i) = rates[i] - rates[i + 1]

function report()
    limit = read_rates("reference-Inf")
    println("backend,side,flat,tilt_response,ripple_response,frame1,frame7,frame17," *
        "max_flux_error,max_finite_error,max_cpu_difference")
    for side in (960, 1000, 1024)
        finite = read_rates("reference-$side")
        cpu = read_rates("cpu-$side")
        for backend in ("cpu", "cuda", "tuned", "fused")
            rates = read_rates("$backend-$side")
            errors = map(relative_error, rates, limit)
            tilt, ripple = map((2, 4)) do i
                relative_error(response(rates, i), response(limit, i))
            end
            flux = maximum(abs.(sum.(rates) ./ sum.(limit) .- 1))
            numerical = maximum(map(relative_error, rates, finite))
            agreement = maximum(map(relative_error, rates, cpu))
            @assert numerical < 3e-5 && agreement < 3e-5
            values = (errors[1], tilt, ripple, errors[6:8]..., flux, numerical, agreement)
            println(join((backend, side, round.(values; sigdigits=6)...), ','))
        end
    end
end

report()
