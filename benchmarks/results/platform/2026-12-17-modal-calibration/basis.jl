# The graph Laplacian orders actuator commands by the squared difference
# between neighbors. Omit only the constant command of a connected pupil.
function smooth_modes(coords)
    n = size(coords, 1)
    d²(i, j) = sum(abs2(coords[i, a] - coords[j, a]) for a in axes(coords, 2))
    pitch² = minimum(d²(i, j) for i in 2:n for j in 1:i-1)
    L = zeros(n, n)
    for i in 2:n, j in 1:i-1
        d²(i, j) <= pitch² * 1.001 || continue
        L[i, i] += 1
        L[j, j] += 1
        L[i, j] = L[j, i] = -1
    end
    λ, Q = eigen(Symmetric(L))
    λ[2] > 1e-10 || throw(ArgumentError("disconnected actuator grid"))
    return λ[2:end], Q[:, 2:end]
end

function calibrated_basis(reg, completion)
    active = findall(reg.control)
    @assert completion[active, :] == I
    λ, directions = smooth_modes(Float64.(reg.coords[active, :]))
    commands = Float32.(completion * directions)
    opd = Matrix{Float32}(undef, count(reg.support), size(commands, 2))
    for j in axes(commands, 2)
        # Measure in nm with a finite probe. Do not remove physical piston
        # in the camera input. Remove it only when measuring pupil RMS.
        field = reg.s.response.surface(commands[:, j] .* 1f-8)
        pupil = Float64.((field - reg.s.flat)[reg.support]) .* 1e8
        pupil .-= mean(pupil)
        scale = sqrt(mean(abs2, pupil))
        @assert scale > 0 && isfinite(scale)
        commands[:, j] ./= scale
        opd[:, j] .= pupil ./ scale
    end
    println("basis ", size(opd), " command peak ", maximum(abs, commands))
    @assert maximum(abs, commands) * reg.s.recipe["poke_m"] < 1e-6
    return (; λ, commands, opd)
end

function incident(reg, basis, a)
    cmd = basis.commands[:, eachindex(a)] * Float32.(a .* 1e-9)
    @assert maximum(abs, cmd) <= 1f-6
    return copy(reg.s.response.surface(cmd))
end

function probe(s, field, h)
    plus = measurement(observation(s, h .* field))
    minus = measurement(observation(s, -h .* field))
    return (plus .- minus) ./ (2h)
end

function acquire_response(reg, basis, scratch; start=1)
    s = reg.s
    h = Float32(s.recipe["poke_m"] * 1e9)
    cols = size(basis.commands, 2)
    flat = measurement(observation(s, s.flat))
    nlow = length(graph_output(s.llowfs, :intensity))
    data = joinpath(scratch, "columns.bin")
    open(data, start == 1 ? "w" : "a") do io
        @assert filesize(data) == (start - 1) * sizeof(flat)
        t = time()
        for j in start:cols
            field = s.response.surface(basis.commands[:, j] .* 1f-9) - s.flat
            v = probe(s, field, h)
            @assert all(isfinite, v)
            write(io, v)
            if j == 1 || j % 32 == 0 || j == cols
                flush(io)
                println("probe ", j, "/", cols, " seconds ", time() - t)
                flush(stdout)
            end
        end
    end
    @assert measurement(observation(s, s.flat)) == flat
    return (; flat, nlow)
end
