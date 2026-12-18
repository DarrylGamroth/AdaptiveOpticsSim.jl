# A CPU feasibility check on the standalone compiled model. No changes to
# production traversal, FFT schedules, input bindings or channel weights.
using AdaptiveOpticsSim, Proper, FITSIO, YAML, LinearAlgebra, Test
import AdaptiveOpticsSim.AlgorithmGraphs as AG
const P = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
BLAS.set_num_threads(1)

function prepare_model(model, T)
    metadata, reader = AG._read_compiled_optical_model(model)
    return Optics.prepare_compiled_optical_paths(metadata, reader; T, summation=:coherent_modes)
end

# Ordinary absolute images on the standalone grid, before detector MTF.
function absolute(owner, dm)
    w = owner.workspace
    copyto!(owner.inputs.dm_opd, dm)
    P._compiled_paths_slow!(owner, false, false)
    P._compiled_paths_fast_scalar!(w.closed_envelopes, w.closed_sources, owner, true)
    P._compiled_paths_fast_scalar!(w.only_envelopes, w.only_sources, owner, false)
    P._compiled_paths_open_envelopes!(owner.plan, w)
    return map(i -> copy(Optics.synthesize_spectrum!(owner.synthesis[i])), (1, 2))
end

function increment!(owner, dm)
    plan, w = owner.plan, owner.workspace
    offset = 0
    for (index, path) in enumerate(plan.paths)
        prefix = path.prefix
        i = only(findall(op -> op.kind == P.PathLiveScreen && op.source == 1, prefix))
        copyto!(w.field, path.entrance)
        P._compiled_paths_execute_reference!(owner, prefix, offset, 1, i-1)
        op = prefix[i]
        work = w.operations[offset+i].dense
        opd = P._compiled_paths_interpolate!(work, op.array, dm, w.mul_coefficients)
        # At the live mirror the unperturbed field already includes fitted
        # optics. Propagate B, keeping the i in ΔE = iB for the final sum.
        @. w.field *= 2 * sinpi(opd / op.wavelength_m) * cispi(opd / op.wavelength_m)
        P._compiled_paths_execute_reference!(owner, prefix, offset, i+1, length(prefix))
        offset += length(prefix)
        slot = P._compiled_paths_slot(path.path_index, path.anchor_index, plan.n_anchor)
        copyto!(w.prefix, w.field)
        for (sequence, sources, number) in ((path.closed, w.closed_sources, 2index-1),
                (path.only, w.only_sources, 2index))
            copyto!(w.field, w.prefix)
            P._compiled_paths_execute_reference!(owner, sequence, offset, 1, length(sequence))
            P._compiled_paths_stage_image!(nothing, owner, number, sources[slot], false)
            offset += length(sequence)
        end
    end
    for a in 1:plan.n_anchor
        w.closed_sources[a] .*= plan.main_phase
        w.only_sources[a] .*= plan.main_phase
    end
    # A free ghost has no DM dependence and stays only in the reference.
    P._compiled_paths_fast_scalar!(w.closed_envelopes, w.closed_sources, owner, false)
    P._compiled_paths_fast_scalar!(w.only_envelopes, w.only_sources, owner, false)
    P._compiled_paths_open_envelopes!(plan, w)
end

# Dense host check for this bounded fitted model. Contract the anchor and
# path weights within each coherent mode before computing the cross term.
function signed_change(synthesis, reference, ::Type{T}) where {T}
    plan = synthesis.plan
    @assert plan.summation == :coherent_modes
    stack_fields(fields) = Complex{T}.(reduce(hcat, vec.(fields)))
    A = stack_fields(reference)
    B = stack_fields(synthesis.envelopes)
    out = zeros(T, size(A, 1))
    for c in eachindex(plan.channels)
        scale = T(plan.weights[c].residual_amplitude)
        paths = Complex{T}.(plan.coefficients[c, :]) .* Complex{T}.(plan.mode_factors[c])
        W = scale .* kron(paths, Complex{T}.(plan.basis[c, :]))
        e, b = A * W, B * W
        for j in axes(e, 2), i in axes(e, 1)
            out[i] += abs2(b[i, j]) - 2imag(conj(e[i, j]) * b[i, j])
        end
    end
    return reshape(out, size(first(reference)))
end

function compare(io, root, profile)
    file = abspath(joinpath(root, "optics/generated", profile, "sky.yaml"))
    dm = Float32[1e-10 * sinpi((i - 65) / 17) * cospi((j - 65) / 19) for i in 1:128, j in 1:128]
    function ordinary(T)
        model = prepare_model(file, T)
        base = absolute(model, zero(dm))
        signal = absolute(model, dm)
        return signal .- base
    end
    truth = ordinary(Float64)
    GC.gc()
    model = prepare_model(file, Float32)
    base = absolute(model, zero(dm))
    refs = map(i -> copy.(model.synthesis[i].envelopes), (1, 2))
    increment!(model, dm)
    response(T) = map(i -> signed_change(model.synthesis[i], refs[i], T), (1, 2))
    signed, wide = response(Float32), response(Float64)
    direct = absolute(model, dm) .- base
    for (arm, u, v, high, ref) in zip((:unfringed, :fringed), direct, signed, wide, truth)
        error(x) = norm(x - ref) / norm(ref)
        println(io, join((profile, arm, error(u), error(v), error(high)), ','))
        flush(io)
        @test max(error(v), error(high)) < 0.005
        @test error(v) < error(u)
    end
end

open(ARGS[2], "w") do io
    println(io, "model,arm,ordinary_error,differential_error,widened_error")
    for profile in ("fitted-no-ghosts", "fitted")
        compare(io, ARGS[1], profile)
        GC.gc()
    end
end
