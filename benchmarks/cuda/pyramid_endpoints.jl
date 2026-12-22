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
    scale = WavefrontSensors.pyramid_bfft_amplitude_scale(eltype(out), n)
    function enqueue!()
        planes = WavefrontSensors._pyramid_modulated_planes!(workspace, batch, args, mask,
            style, Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
        Backends.launch_kernel_async!(style,
            WavefrontSensors.pyramid_modulation_batch_intensity_kernel!,
            transpose(out), planes, scale, 1; ndrange=size(out))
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

function compare_endpoints(T, n, width, count)
    stack = CUDA.zeros(Complex{T}, n, n, count)
    pair = Provider._packed_forward_plans(stack, width, Provider.FusedMaskEndpoints)
    ws = last(pair)
    @assert !isnothing(ws.intensity) && !isnothing(ws.load)
    Provider._trial_input!(ws.store.data)
    field = Provider._trial_input!(similar(stack, width, width))
    phases = ntuple(_ -> Provider._trial_input!(similar(stack, width, count)), 2)
    weights = CUDA.CuArray(collect(range(T(0.1), one(T); length=count)))
    phasor = Optics._CenteringPhasor(Optics._fraunhofer_centering_phases(field, n))
    out = similar(stack, T, n, n)
    pupil = (; amplitude=abs.(field), phase=copy(field), scale=T(0.71))
    for input in (field, pupil)
        trial = (; stack, input, phases, weights, phasor, out)
        graphs = ntuple(k -> endpoint_graph(trial, pair, iseven(k), k > 2), 4)
        errors = T[]
        for factor in (one(T), T(0.37))
            weights .*= factor
            expected = Matrix{T}(undef, n, n)
            for (k, graph) in pairs(graphs)
                fill!(out, T(NaN))
                fill!(ws.intensity.data, T(NaN))
                fill!(ws.columns, Complex{T}(NaN))
                CUDA.synchronize()
                replay!(graph.captured, graph.context)
                if k == 1
                    copyto!(expected, out)
                end
                push!(errors, norm(Array(out) - expected) / norm(expected))
            end
        end
        @test maximum(errors) < (T === Float32 ? 3e-5 : 2e-12)
        kind = input === field ? "field" : "pupil"
        println(join((T, n, width, count, kind, replay_medians(graphs)..., maximum(errors)), ','))
    end
end

println("type,side,pupil,batch,input,mask_us,load_us,intensity_us,both_us,max_relative_error")
for T in (Float32, Float64)
    compare_endpoints(T, 256, 64, 8)
    compare_endpoints(T, 1152, 288, 4)
end
compare_endpoints(Float32, 640, 160, 8)
compare_endpoints(Float32, 960, 240, 24)
compare_endpoints(Float64, 960, 240, 4)
