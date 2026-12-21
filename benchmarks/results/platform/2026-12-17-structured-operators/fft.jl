include("measure.jl")
import AdaptiveOpticsSim.Optics as O

include("../../../support/entrance_transforms.jl")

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
