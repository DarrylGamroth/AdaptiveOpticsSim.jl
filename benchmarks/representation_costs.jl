# Run from an environment with both public checkouts and DelimitedFiles.
using LinearAlgebra
import AdaptiveOpticsCalibration as C
import AdaptiveOpticsSim as S
if "cuda" in ARGS
    import CUDA
end
include(joinpath(pkgdir(C), "benchmark", "representation_costs.jl"))
using .RepresentationCosts: trial, measure, relative, environment
include("support/revolt_like_hil_common.jl")

Base.@noinline function surface!(dm, map)
    commands = S.Optics.prepare_actuator_commands!(dm)
    mul!(dm.state.opd_vec, map, commands)
    return dm.state.opd
end

Base.@noinline function surface!(dm, ::Nothing)
    update_surface!(dm)
    return dm.state.opd
end

function frame!(ctx, map)
    reset_opd!(ctx.pupil)
    mul!(ctx.extrapolated_command, ctx.extrapolation_backend, ctx.active_command)
    revolt_scatter_active_command!(ctx.dm.state.coefs, ctx.extrapolated_command,
        ctx.active_indices_backend)
    surface!(ctx.dm, map)
    apply_surface!(ctx.pupil, ctx.dm, DMReplace())
    revolt_like_form_rate!(ctx)
    return revolt_like_acquire!(ctx)
end

function context(backend_name, roi)
    return build_revolt_like_hil_context(; backend_name, roi,
        config_dir=joinpath(@__DIR__, "assets", "revolt_like"), rng=runtime_rng(31))
end

function fixture(target, roi, sync)
    make() = context(target, roi)
    ctx = make()
    host = target == "cpu" ? ctx : context("cpu", roi)
    dm = ctx.dm
    sample() = S.Optics.materialize_influence_matrix(dm)
    D = sample()
    reference = target == "cpu" ? D : S.Optics.materialize_influence_matrix(host.dm)
    G = dm.state.modes
    @assert !isnothing(dm.state.separable_x)
    coefficients = sizeof(dm.state.separable_x) + sizeof(dm.state.separable_y_t)
    geometry = sizeof(G.pupil_backend) + sizeof(G.coordinates_backend)
    println("# samples=", size(D, 1), " commands=", size(D, 2),
        " active=", length(ctx.active_command), " host_geometry=",
        sizeof(G.pupil_host) + sizeof(G.coordinates_host))
    variants = ((:dense, D, sizeof(D), 0), (:analytic, G, geometry, 0),
        (:factored, nothing, coefficients + sizeof(G.pupil_backend),
            sizeof(dm.state.separable_tmp)))
    command = Array(ctx.active_command)
    errors = zeros(2, length(variants))
    expected_opd = similar(host.dm.state.opd)
    previous = nothing
    for input in (reverse(command), command)
        copyto!(host.active_command, input)
        expected = copy(frame!(host, reference))
        opd = copyto!(expected_opd, host.dm.state.opd)
        @assert norm(expected) > 0 && norm(opd) > 0
        isnothing(previous) || @assert relative(previous, expected) > 1e-3
        previous = expected
        copyto!(ctx.active_command, input)
        for (i, (_, op, _, _)) in enumerate(variants)
            fill!(ctx.tiled_frame, NaN32)
            fill!(dm.state.opd, NaN32)
            frame!(ctx, op)
            sync()
            errors[1, i] = max(errors[1, i], relative(dm.state.opd, opd))
            errors[2, i] = max(errors[2, i], relative(ctx.tiled_frame, expected))
        end
    end
    println("# errors ", errors)
    @assert maximum(errors[1, :]) < 2e-5
    @assert maximum(errors[2, :]) < 2e-4
    label = "revolt-$(16roi)"
    measure(label * "-setup", (trial(:plant, make), trial(:materialize, sample),
        trial(:factors, () -> S.Optics.build_separable_influence!(dm, ctx.tel))),
        sync; count=1)
    for (_, op, _, _) in variants
        fill!(dm.state.opd, NaN32)
        @assert relative(surface!(dm, op), expected_opd) < 2e-5
    end
    for (row, name, run) in ((1, "surface", op -> surface!(dm, op)),
            (2, "frame", op -> frame!(ctx, op)))
        cases = ntuple(length(variants)) do i
            method, op, retained, scratch = variants[i]
            trial(method, () -> run(op), retained, scratch, errors[row, i])
        end
        measure(label * "-" * name, cases, sync; count=7)
    end
end

function benchmark(target)
    _, sync = environment(target)
    S.Backends.set_fft_provider_threads!(1)
    println("# AOS ", pkgversion(S))
    for roi in (8, 22)
        fixture(target, roi, sync)
        GC.gc()
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark(only(ARGS))
end
