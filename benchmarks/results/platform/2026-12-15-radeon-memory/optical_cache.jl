# In a fresh process pass hil, yaml or application. Use --measure on the old revision.
order = first(ARGS)
if order == "application"
    using AdaptiveOpticsSim, AdaptiveOpticsSimPipeWireHIL, PipeWireAORTC
    using Proper, AMDGPU, FITSIO
elseif order in ("hil", "yaml")
    using Proper, AMDGPU, AdaptiveOpticsSim
    if order == "yaml"
        using YAML
    else
        using AdaptiveOpticsSimPipeWireHIL
    end
else
    error("expected hil, yaml or application")
end

# Ask for the public call signatures independently of the internal train steps.
# A missing cache entry can be compiled without executing any device operations.
function check_cache(order)
    field = Base.promote_op(AMDGPU.ROCMatrix{ComplexF32}, UndefInitializer, Int, Int)
    context = Base.promote_op(Proper.RunContext, Type{field})
    wf = Proper.WaveFront{Float32,field,fieldtype(context, :workspace),Float64}
    @assert isconcretetype(wf) && isconcretetype(context)
    total = 0
    for (f, types) in ((Proper.prop_circular_aperture, (wf, Float64)),
            (Proper.prop_lens, (wf, Float64, context, String)),
            (Proper.prop_propagate, (wf, Float64, context, String)))
        before = Base.jit_total_bytes()
        sample = @timed precompile(f, types)
        emitted = Base.jit_total_bytes() - before
        @assert sample.value
        println(join((order, nameof(f), sample.time * 1e3, sample.bytes, emitted), ','))
        total += emitted
    end
    return total
end

println("order,operation,elapsed_ms,host_bytes,jit_bytes")
emitted = check_cache(order)
if !("--measure" in ARGS)
    @assert iszero(emitted) "optical calls recompiled after loading $order"
end
@assert !any(pkg -> pkg.name in ("CUDA", "CUDACore"), keys(Base.loaded_modules))
