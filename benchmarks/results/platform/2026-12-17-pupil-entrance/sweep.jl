# Include after replay.jl in the candidate process. Both methods use the
# same live input and retained maps, independent of the preparation choice.
function sweep!(io, context, target, n, p)
    config = (; resolution=n, pupil_resolution=p, diameter_m=0.012, wavelength_um=1.55,
        steps=((op="multiply", amplitude=1.0),))
    plan = proper_optical_train_node_factory(; T=Float32)(:train, config, (;)).config
    inputs = (; pupil_amplitude=Storage(ones(Float32, p, p)),
        pupil_opd=Storage(Float32[400e-9 * (i - 0.4j) / p for i in 1:p, j in 1:p]))
    outputs = (; output=Storage(zeros(Float32, n, n)))
    owner = P._prepare_optical_train(plan, inputs, outputs, target; whole_train=false)
    w = owner.workspace
    phase = Proper._prepare_phase(w.wavefront)
    full = entrance((; context), owner, phase, P._begin_full_entrance!)
    lazy = entrance((; context), owner, phase, P._begin_padded_pupil!)
    full()
    expected = copy(Array(w.wavefront.field))
    lazy()
    @assert Array(w.wavefront.field) == expected
    measure(io, lazy, "$(n)x$p", "entrance", device == "cpu" ? 4 : 64, full)
end

open(joinpath(results, "sweep-$device.csv"), "w") do io
    println(io, "revision,device,graph,stage,block,host_bytes,device_calls,refresh,ns")
    target = B.compute_device(Storage(zeros(Float32, 1)))
    context = B._prepare_device_execution_context(target)
    B._with_prepared_device_execution_context(context) do
        for n in (128, 256, 512, 1024), ratio in (8, 2)
            sweep!(io, context, target, n, n ÷ ratio)
        end
    end
end
