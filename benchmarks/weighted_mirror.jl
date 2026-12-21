include("support/paired_samples.jl")
import AdaptiveOpticsCalibration as C
using AdaptiveOpticsSim.Optics
using AdaptiveOpticsSim.Calibration

function solve_case(io, dm, T, side, name, b, w, transform, D, ref)
    backend = AOS.Backends.compute_device(b)
    # Force one eligible builder at a time. No policy inferred from synthetic costs.
    choice = C.Reconstructors.RepresentationChoice(; uses=1, max_bytes=1, max_error=0,
        requested=name)
    costs = NamedTuple{(name,)}(((; backend, setup=0, apply=1, error=0, bytes=1),))
    tol = T === Float32 ? T(1e-4) : T(1e-9)
    function setup()
        plan = AOS.Calibration.prepare_weighted_fit(dm, w, transform; rtol=tol, max_iterations=60,
            representation=(choice, costs))
        return plan, C.allocate_workspace(plan), C.allocate_result(plan)
    end
    Base.donotdelete(setup())
    sync_device()
    start = time_ns()
    p, work, out = setup()
    sync_device()
    setup_us = (time_ns() - start) / 1000
    action() = C.process!(out, work, p, b)
    fresh = Array(C.process(p, b).commands)
    fill!(out.commands, T(9))
    invalid = fill!(similar(b), T(NaN))
    rejected = try
        C.process!(out, work, p, invalid)
        false
    catch err
        err isa ArgumentError || rethrow()
        true
    end
    @assert rejected && all(==(T(9)), out.commands)
    C.process!(out, work, p, -b)
    @assert isapprox(Array(out.commands), -fresh; rtol=tol)
    fill!(out.commands, T(NaN))
    action()
    x = Float64.(Array(out.commands))
    @assert x == fresh
    command_error = norm(x - ref) / norm(ref)
    weights, target = Array(w), Array(b)
    residual = weights .* (D * x - target)
    normal = D' * (weights .* residual) + x
    stationarity = norm(normal) / norm(D' * (weights.^2 .* target))
    @assert max(command_error, stationarity) < 10tol
    response = p.response
    retained = if name == :native
        sizeof(response.pupil_backend) + sizeof(response.coordinates_backend)
    elseif name == :dense
        sizeof(response)
    else
        sizeof(response.vertical) + sizeof(response.horizontal) + sizeof(response.weights)
    end
    timing = samples(action, 201)
    println(io, join((first(ARGS), T, side, name, setup_us, retained, array_bytes(work),
        out.iterations, command_error, norm(residual), stationarity, timing...), ','))
    flush(io)
end

function fixture(io, T, side)
    tel = Telescope(; resolution=side, diameter=8, central_obstruction=0.2, T,
        backend=selector)
    dm = DeformableMirror(tel; n_act=4, influence_width=0.3, T)
    M = dm.state.modes
    m, n = size(M)
    # Independent evaluation on the CPU in double precision.
    axis = ((1:side) .- (side + 1) / 2) ./ (side / 2)
    coords = M.coordinates_host
    D = [M.pupil_host[i] * exp(-((axis[mod1(i, side)] - coords[1, k])^2 +
        (axis[cld(i, side)] - coords[2, k])^2) / (2 * 0.3^2)) for i in 1:m, k in 1:n]
    w = T.(range(0.5, 1; length=m) ./ side)
    b = T.(1e-8 .* (D * sin.(1:n) .+ 0.1 .* cos.(1:m)))
    A = w .* D
    ref = (A' * A + I) \ (A' * (Float64.(w) .* b))
    for name in (:native, :dense, :factored)
        solve_case(io, dm, T, side, name, storage(b), storage(w), storage(ones(T, n)), D, ref)
    end
end

open(ARGS[2], "w") do io
    println(io, "backend,type,side,map,setup_us,response_B,scratch_B,iterations,command_error,residual_m,normal_relative," * sample_names)
    for T in (Float32, Float64), side in (128, 352)
        fixture(io, T, side)
    end
end
