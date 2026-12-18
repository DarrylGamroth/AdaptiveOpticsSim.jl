include("measure.jl")
import AdaptiveOpticsSim.Optics as O

# A supported pupil can be packed into an n × p strip. The first FFT
# leaves the omitted columns identically zero. Expand before axis two.
@kernel function place_kernel!(out, input, row_offset, col_offset)
    i, j = @index(Global, NTuple)
    @inbounds out[i + row_offset, j + col_offset] = input[i, j]
end

function center!(out, input)
    fill!(out, zero(eltype(out)))
    offsets = fld.(size(out), 2) .- fld.(size(input), 2)
    place_kernel!(get_backend(out), (32, 8))(out, input, offsets...; ndrange=size(input))
    return nothing
end

function center!(out::Matrix, input)
    fill!(out, zero(eltype(out)))
    rows, cols = fld.(size(out), 2) .- fld.(size(input), 2)
    @inbounds for j in axes(input, 2), i in axes(input, 1)
        out[i + rows, j + cols] = input[i, j]
    end
    return nothing
end

function transpose_centered!(out, input)
    offset = fld(size(out, 1), 2) - fld(size(input, 2), 2)
    B._transpose_fft_planes!(B.execution_style(out), out, input,
        B.launch_kernel_async!, offset == 0 ? nothing : offset)
end

function transpose_centered!(out::Matrix, input)
    offset = fld(size(out, 1), 2) - fld(size(input, 2), 2)
    offset == 0 || fill!(out, zero(eltype(out)))
    # Bound the working set of the strided stores.
    @inbounds for start in 1:16:size(input, 1), j in axes(input, 2)
        for i in start:min(start + 15, size(input, 1))
            out[j + offset, i] = input[i, j]
        end
    end
end

function prepare_split(context, field, input, first_axis, transfer)
    spectrum = similar(field)
    forward = B._prepare_inplace_fft(B.plan_fft_backend!(first_axis, (1,)))
    second = B._prepare_inplace_fft(B.plan_fft_backend!(spectrum, (1,)))
    backward = B._prepare_inplace_fft(B.plan_bfft_backend!(spectrum, (1,)))
    final = B._prepare_inplace_fft(O._fresnel_backward_axis!(field, (1,)))
    return prepare_run(context) do
        center!(first_axis, input)
        B.enqueue_fft_plan!(first_axis, forward)
        transpose_centered!(spectrum, first_axis)
        B.enqueue_fft_plan!(spectrum, second)
        O._complex_hadamard_async!(B.execution_style(spectrum), spectrum, transpose(transfer))
        B.enqueue_fft_plan!(spectrum, backward)
        transpose_centered!(field, spectrum)
        B.enqueue_fft_plan!(field, final)
    end
end

function prepare_strided(context, field, input, strip, transfer, inverse)
    first = B._prepare_inplace_fft(B.plan_fft_backend!(strip, (1,)))
    second = B._prepare_inplace_fft(B.plan_fft_backend!(field, (2,)))
    return prepare_run(context) do
        center!(strip, input)
        B.enqueue_fft_plan!(strip, first)
        center!(field, strip)
        B.enqueue_fft_plan!(field, second)
        O._complex_hadamard_async!(B.execution_style(field), field, transfer)
        B.enqueue_fft_plan!(field, inverse)
    end
end

function prepare_native(context, field, input, transfer, fft)
    return prepare_run(context) do
        center!(field, input)
        O._enqueue_fresnel!(field, transfer, fft)
    end
end

function trial(io, context, n, p)
    println("Planning ", n, " × ", p)
    flush(stdout)
    label = "$(n)x$p"
    field = Storage(zeros(ComplexF32, n, n))
    input = Storage(zeros(ComplexF32, p, p))
    strip = similar(field, n, p)
    # H(fx,fy) = exp(-i π λ z fx²) exp(-i π λ z fy²).
    freq = [min(i, n - i) / (n * 0.012 / p) for i in 0:(n - 1)]
    axis = ComplexF32.(cispi.((-1.55e-6 * 0.04) .* freq.^2))
    dense = Storage(axis .* transpose(axis))
    weights = Storage(axis)
    transfer = O._SeparableFresnel{ComplexF32,typeof(weights)}(weights)
    fft = O._NativeFresnelFFT(B._prepare_inplace_fft(B.plan_fft_backend!(field)),
        B._prepare_inplace_fft(B.plan_ifft_backend!(field)))
    runs = (; native=prepare_native(context, field, input, dense, fft),
        axes=prepare_native(context, field, input, transfer, fft),
        strided=prepare_strided(context, field, input, strip, transfer, fft.inverse),
        transposed=prepare_split(context, field, input, field, transfer),
        pruned=prepare_split(context, field, input, strip, transfer))
    if device == "cpu"
        measured = O._NativeFresnelFFT(B.plan_repeated_fft_backend!(field),
            B.plan_repeated_ifft_backend!(field))
        runs = merge(runs, (; measured=prepare_native(context, field, input, dense, measured)))
    end
    for slope in (0, 1, 0)
        pupil = ComplexF32[(0.8 + 0.1sin(0.3i - 0.5j)) *
            cispi(2 * slope * 400e-9 * (i - 0.4j) / (p * 1.55e-6)) for i in 1:p, j in 1:p]
        copyto!(input, pupil)
        path = joinpath(results, "$label-$slope.bin")
        for (name, (run!, _)) in pairs(runs)
            fill!(field, ComplexF32(NaN, NaN))
            fill!(strip, ComplexF32(NaN, NaN))
            run!()
            out = Array(field)
            if device == "cpu" && name == :native && !isfile(path)
                write(path, out)
            end
            ref = read!(path, similar(out))
            field_error = norm(out - ref) / norm(ref)
            image_error = norm(abs2.(out) - abs2.(ref)) / norm(abs2.(ref))
            flux_error = abs(sum(x -> Float64(abs2(x)), out) /
                sum(x -> Float64(abs2(x)), pupil) - 1)
            println("parity,$label,$slope,$name,$field_error,$image_error,$flux_error")
            @assert max(field_error, image_error, flux_error) < 3e-5
        end
    end
    compare(io, label, runs, device == "cpu" ? (n > 1024 ? 1 : 3) : (n > 1024 ? 4 : 12))
end

experiment("fft") do io, context
    for (n, p) in ((512, 63), (1024, 102), (3072, 240))
        trial(io, context, n, p)
        GC.gc(true)
    end
end
