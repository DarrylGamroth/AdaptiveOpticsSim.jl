# Run with the benchmarks/cuda project on an eligible device.
include("sensor_replay.jl")

function endpoint_graph(trial, pair, use_load, use_intensity)
    (; stack, input, phases, phasor, weights, out) = trial
    forward, backward, ws = pair
    n, _, count = size(stack)
    width = size(first(phases), 1)
    workspace = Provider.PackedForwardWorkspace(ws.columns, ws.second_axis, ws.padding,
        ws.store, use_intensity ? ws.intensity : nothing, use_load ? ws.load : nothing)
    batch = (; field_stack=stack, fft_plan=forward, bfft_plan=backward, batch_size=count,
        operating_weights=weights)
    args = (; input, phases, phasor, offset=div(n - width, 2), resolution=width, first_point=1)
    style = Backends.execution_style(stack)
    mask = transpose(ws.store.data)
    function enqueue!()
        planes = WavefrontSensors._pyramid_modulated_planes!(workspace, batch, args, mask,
            style, Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
        Backends.launch_kernel_async!(style,
            WavefrontSensors.pyramid_modulation_batch_intensity_kernel!,
            transpose(out), planes, inv(Float32(n*n)), 1; ndrange=size(out))
    end
    context = Backends._prepare_device_execution_context(out)
    CUDA.synchronize()
    captured = Backends._with_prepared_device_execution_context(context) do
        enqueue!()
        Backends._synchronize_context_blocking!(context)
        Backends._capture_prepared_device_graph(enqueue!, context)
    end
    return (; captured, context, enqueue!)
end

function compare_endpoints(n, width, count)
    stack = CUDA.zeros(ComplexF32, n, n, count)
    pair = Provider._packed_forward_plans(stack, width, Provider.FusedMaskEndpoints)
    ws = last(pair)
    @assert !isnothing(ws.intensity) && !isnothing(ws.load)
    Provider._trial_input!(ws.store.data)
    field = Provider._trial_input!(similar(stack, width, width))
    phases = ntuple(_ -> Provider._trial_input!(similar(stack, width, count)), 2)
    weights = CUDA.CuArray(collect(range(0.1f0, 1f0; length=count)))
    phasor = Optics._CenteringPhasor(Optics._fraunhofer_centering_phases(field, n))
    out = similar(stack, Float32, n, n)
    pupil = (; amplitude=abs.(field), phase=copy(field), scale=0.71f0)
    for input in (field, pupil)
        trial = (; stack, input, phases, weights, phasor, out)
        graphs = ntuple(k -> endpoint_graph(trial, pair, iseven(k), k > 2), 4)
        errors = Float32[]
        for factor in (1f0, 0.37f0)
            weights .*= factor
            expected = Matrix{Float32}(undef, n, n)
            for (k, graph) in pairs(graphs)
                fill!(out, NaN32)
                fill!(ws.intensity.data, NaN32)
                fill!(ws.columns, ComplexF32(NaN))
                CUDA.synchronize()
                replay!(graph.captured, graph.context)
                if k == 1
                    copyto!(expected, out)
                end
                push!(errors, norm(Array(out) - expected) / norm(expected))
            end
        end
        @test maximum(errors) < 3e-5
        kind = input === field ? "field" : "pupil"
        println(join((n, width, count, kind, replay_medians(graphs)..., maximum(errors)), ','))
    end
end

println("side,pupil,batch,input,mask_us,load_us,intensity_us,both_us,max_relative_error")
compare_endpoints(640, 160, 8)
compare_endpoints(960, 240, 24)
