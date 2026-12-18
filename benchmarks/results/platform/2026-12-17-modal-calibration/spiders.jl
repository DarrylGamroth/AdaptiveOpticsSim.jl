using TOML

function measured_bundle(source, config, out)
    mkpath(out)
    read_scc(name) = read_image(joinpath(source, "SCC", name * ".fits"))
    read_low(name) = read_image(joinpath(source, "LOWFS", name * ".fits"))
    # The on-disk Julia arrays are ordered pixel × output or mode × actuator.
    commands(name) = Float64.(permutedims(read_scc(name * "-modes-to-actus")))
    low = Float64.(permutedims(read_low("lowfs-modes-to-actus")))
    high = commands("valid")
    hidden = commands("invalid")
    nl, nh = size(low, 2), size(high, 2)
    analysis = Float64.(permutedims(read_scc("valid-actus-to-modes")))
    println("original low retention ", norm(high * (analysis * low)) / norm(low))
    # The rejected block already contains the low orders. Locate them by
    # measured column equality, without assuming their order or a count.
    remove = map(eachcol(low)) do column
        only(findall(==(column), eachcol(hidden)))
    end
    joint = split_basis(low, high, hidden[:, setdiff(axes(hidden, 2), remove)])
    A, M = joint.analysis, joint.synthesis
    @assert norm(A * M - I) < 1e-9 && norm(A * joint.hidden) < 1e-9
    @assert norm(joint.reject * M) < 1e-9

    probes = commands("fourier")
    fitted = commands("scc")
    mask = read_scc("mask-overall") .!= 0
    cube = read_scc("differential-response-images-spotmasked")
    @assert size(cube) == (size(mask)..., size(probes, 2))
    response = Float64.(reshape(cube, length(mask), :)[vec(mask), :])
    D = response * (transpose(probes) * fitted)
    fit = ridge(D, 100)
    original = permutedims(read_scc("scc-image-to-actus"))
    @assert eltype(original) == Float32 && size(original, 2) == count(mask)
    err = relative(fitted * fit.K, original)
    println("archive ", err, " lambda ", fit.λ, " rank ", count(>(1e-4 * first(fit.s)), fit.s))
    @assert err < 1e-5

    # Prevent low-order leakage from the fitted SCC nuisance coordinates.
    target = analysis * original
    restricted = high * target
    packed = pack_half(permutedims(restricted), 1f6)
    path = write_image(joinpath(out, "scc-packed.fits"), packed)
    decoded = permutedims(unpack_half(read_image(path), 1f6))
    error = relative(A[nl+1:end, :] * decoded, target)
    leakage = norm(A[1:nl, :] * decoded) / norm(target)
    println("transport error ", error, " leakage ", leakage)
    @assert max(error, leakage) < 0.001
    gain = vcat(read_low("default-gains"), read_scc("default-gains"))
    @assert length(gain) == size(M, 2)
    files = Dict("image_to_actus" => path)
    for (key, array) in (("modes_to_actus", M), ("actus_to_modes", A),
            ("invis_modes_to_actus", joint.hidden), ("actus_to_invis_modes", joint.reject),
            ("gain", gain))
        data = ndims(array) == 1 ? array : permutedims(array)
        files[key] = write_image(joinpath(out, key * ".fits"), Float32.(data))
    end
    # The archived LOWFS map is mode × pixel. The service multiplies
    # transpose(file) by the valid pixel vector, so write pixel × mode.
    L = Float64.(read_low("image-to-modes"))
    @assert size(L) == (nl, count(!iszero, read_low("image-mask")))
    files["image_to_modes"] = write_image(joinpath(out, "low-pixels.fits"),
        Float32.(permutedims(L)))
    doc = TOML.parsefile(config)
    for component in doc["component"]
        get(component, "name", "") in ("Integrator", "SCC", "LOWFS") || continue
        for field in component["event-fields"]
            field[1] == "modes_to_actus" && component["name"] != "Integrator" && continue
            haskey(files, field[1]) || continue
            field[3] = pop!(files, field[1])
        end
    end
    @assert isempty(files)
    open(io -> TOML.print(io, doc), joinpath(out, "spiderman-config.toml"), "w")
    println("orders ", size(M), " hidden ", size(joint.hidden), " low ", size(L))
    return (; low, high, fitted, D, L, M, A, gain, decoded, target, fit, project=analysis * fitted)
end
