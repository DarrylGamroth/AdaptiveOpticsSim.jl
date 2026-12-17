include("replay.jl")

struct PackedColumns{T}
    values::Ptr{T}
    side::UInt32
    width::UInt32
end

struct PaddedTransform{F,B}
    forward::F
    inverse::B
end

function padding_variants(p, inverse)
    ws = p.ws
    source = ws.forward_input
    n, width, planes = size(source)
    @assert (n, n, planes) == size(ws.field_stack)
    @assert 0 < width <= n && ws.padding == (n - width) ÷ 2
    @assert length(ws.field_stack) <= typemax(UInt32)
    load = Ref{Ptr{Cvoid}}(C_NULL)
    AMDGPU.prepare_state()
    status = @ccall mask_library.padding_callback(load::Ref{Ptr{Cvoid}},
        sizeof(eltype(source))::Csize_t)::Cint
    iszero(status) && load[] != C_NULL || error("HIP padding lookup failed ($status)")
    descriptor = PackedColumns(pointer(source), UInt32(n), UInt32(width))
    direction = AMDGPU.rocFFT.rocfft_transform_type_complex_forward
    forward = callback_fft(ws.field_stack, direction, source, descriptor, load, inverse.store)
    return inverse, PaddedTransform(forward, inverse)
end

function propagate!(p, op::PaddedTransform, style)
    ws, batch = p.ws, p.batch
    execute = Backends.enqueue_fft_plan!
    execute(ws.forward_input, batch.fft_plan)
    execute(ws.field_stack, op.forward)
    Backends._transform_transposed!(batch.field_stack, ws.field_stack,
        (op.inverse, batch.bfft_plan), style, Backends.launch_kernel_async!, execute)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(only(ARGS), padding_variants,
        (cases..., (Float32, 64, 17, 3), (Float32, 1024, 480, 32)))
end
