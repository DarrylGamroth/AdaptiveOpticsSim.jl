# Read back the same files that would be sent to the two services.
function verify_bundle(device, out, sp, backend)
    files = Dict(key => values[3] for component in TOML.parsefile(
        joinpath(out, "spiderman-config.toml"))["component"]
        for values in get(component, "event-fields", []) for key in (values[1],)
        if length(values) == 3 && key in ("image_to_actus", "image_to_modes", "actus_to_modes"))
    sc = unpack_half(read_image(files["image_to_actus"]), 1f6)
    lo = read_image(files["image_to_modes"])
    A = read_image(files["actus_to_modes"])
    M = read_image(joinpath(out, "modes_to_actus.fits"))
    g = read_image(joinpath(out, "gain.fits"))
    nl = size(lo, 2)
    rng = Xoshiro(410)
    ys = sp.D * randn(rng, size(sp.D, 2), 8)
    yl = randn(rng, size(lo, 1), 8)
    yl .*= norm(sp.target * ys) / norm(sp.L * yl)
    initial = [sp.L * yl; sp.target * ys]
    apply(A, x) = transpose(device(A)) * device(Float32.(x))
    cmd = device(Float32.(sp.low)) * apply(lo, yl) + apply(sc, ys)
    modes = transpose(device(A)) * cmd
    output = transpose(device(M)) * (device(g) .* modes)
    low_error = relative(Array(modes)[1:nl, :], initial[1:nl, :])
    scc_error = relative(Array(modes)[nl+1:end, :], initial[nl+1:end, :])
    output_error = relative(Array(output), sp.M * (g .* initial))
    unit_error = relative(Array(apply(A, sp.low)), (I(size(A, 2))[:, 1:nl]))
    println("bundle ", backend, " ", (low_error, scc_error, output_error, unit_error))
    @assert unit_error < 1e-5 && max(low_error, scc_error, output_error) < 0.001
end
