# Isolate the CPU first drift. Restore exactly the same padded field and
# geometry before each call, outside the timing.
using AdaptiveOpticsSim, Proper, LinearAlgebra
import AdaptiveOpticsSim.Backends as B
const P = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimProperExt)
BLAS.set_num_threads(1)
B.set_fft_provider_threads!(1)

function measure!(run!::F, wf, initial, input) where {F}
    P._restore_wavefront_geometry!(wf, initial)
    copyto!(wf.field, input)
    start = time_ns()
    bytes = @allocated run!()
    return time_ns() - start, bytes
end

function compare!(io, wf, initial, operators, p)
    n = size(wf.field, 1)
    input = zeros(ComplexF32, n, n)
    for j in 1:p, i in 1:p
        input[mod1(i - fld(p, 2), n), mod1(j - fld(p, 2), n)] =
            (i + 2j) / (3p) * cispi((i - 3j) / p)
    end
    measure!(first(operators), wf, initial, input)
    ref = copy(wf.field)
    for run! in operators
        measure!(run!, wf, initial, input)
        @assert isapprox(wf.field, ref; rtol=3e-5)
    end
    for block in 1:6
        for i in (isodd(block) ? (1, 2, 3) : (3, 2, 1))
            elapsed, bytes = measure!(operators[i], wf, initial, input)
            label = (:ordinary, :pruned_joins, :pruned_strided)[i]
            println(io, join((n, p, block, label, elapsed, bytes), ','))
            if label == :pruned_strided
                @assert iszero(bytes)
            end
        end
    end
    flush(io)
end

function trial(io, n, p, diameter, distance, focal_length)
    ctx = Proper.RunContext(Matrix{ComplexF32})
    field = Proper.ensure_fft_scratch!(Proper.fft_workspace(ctx), n, n)
    wf = Proper.prop_begin!(field, diameter, 1.55e-6; beam_diam_fraction=p/n,
        geometry_type=Float64, context=ctx)
    geometry = Proper.WaveFrontGeometry(diameter, 1.55e-6, n;
        beam_diam_fraction=p/n)
    isnothing(focal_length) || Proper.prop_lens(geometry, focal_length)
    initial = P._wavefront_geometry(geometry)
    steps = P._prepare_train_propagations!(wf, geometry, distance, ctx, Val(:axes))
    @assert first(steps).direction > 0
    pruned = P._prune_first_fft(steps, p, Val(:transposed))
    drift = P.PupilDrift(map(P._cpu_drift_step, pruned), P._wavefront_geometry(geometry))
    empty = similar(field, 0, 0)
    inputs = map(_ -> (), pruned)
    ordinary = () -> Proper.prop_propagate(wf, distance, ctx)
    joined = () -> P._step_train_propagation!(field, pruned, inputs, (), empty)
    strided = () -> P._train_optic!(wf, nothing, drift, ctx)
    compare!(io, wf, initial, (ordinary, joined, strided), p)
end

open(only(ARGS), "w") do io
    println(io, "side,pupil,block,method,ns,host_bytes")
    trial(io, 1024, 102, 7.92, 110.09592, nothing)
    for n in (3072, 4096)
        trial(io, n, 240, 0.012, 0.001385018894419054, 0.76830555)
    end
end
