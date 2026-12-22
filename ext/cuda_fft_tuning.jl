# A task-scoped preparation policy. The graph captures only the chosen
# concrete plan and work areas. No timing or policy lookups occur in replay.
const _tune_ffts = Backends.ScopedValue(false)

Backends.with_fft_tuning(f, ::Backends.CUDABackend) =
    Backends.with(f, _tune_ffts => true)

function _axis_fresnel_fft(values)
    return Backends._prepare_inplace_fft(
        Backends._plan_transposed_fft(values, Optics._fresnel_backward_axis!))
end

function _fft_trial!(scratch, input, transfer, fft, events)
    copyto!(scratch, input)
    CUDA.record(first(events))
    Optics._enqueue_fresnel!(scratch, transfer, fft)
    CUDA.record(last(events))
    CUDA.synchronize(last(events))
    return CUDA.elapsed(events...)
end

# Alternate candidate order and use the median to limit sensitivity to
# an isolated stall. Preserve native execution on ties.
function _choose_fft!(run!, native, transposed)
    a, b = zeros(7), zeros(7)
    for i in eachindex(a)
        if isodd(i)
            a[i] = run!(native)
            b[i] = run!(transposed)
        else
            b[i] = run!(transposed)
            a[i] = run!(native)
        end
    end
    return sort!(b)[4] < sort!(a)[4]
end

function _tune_fresnel(values)
    native = Optics._native_fresnel_fft(values)
    transposed = _axis_fresnel_fft(values)
    # Use an asymmetric, unit-modulus synthetic transfer and independent
    # complex input. Neither the bound graph destination nor the user's
    # incident field can be used as trial scratch during preparation.
    T = eltype(values)
    input, transfer = similar(values), similar(values)
    rows = CuArray(real(T).(axes(values, 1)))
    columns = transpose(CuArray(real(T).(axes(values, 2))))
    input .= complex.(sin.(rows .+ 2 .* columns), cos.(3 .* rows .- columns))
    transfer .= cispi.(rows ./ 17 .- columns ./ 23)
    scratch = similar(values)
    events = (CUDA.CuEvent(), CUDA.CuEvent())
    trial!(fft) = _fft_trial!(scratch, input, transfer, fft, events)
    trial!(native)
    reference = copy(scratch)
    trial!(transposed)
    isapprox(scratch, reference; rtol=real(T) === Float32 ? 3e-5 : 2e-12) ||
        error("CUDA Fresnel strategies disagree")
    return _choose_fft!(trial!, native, transposed) ? transposed : native
end

function Optics._prepare_fresnel_fft(values::CuMatrix{T,CUDA.DeviceMemory}) where
        {T<:Union{ComplexF32,ComplexF64}}
    _tune_ffts[] || return Optics._native_fresnel_fft(values)
    return _tune_fresnel(values)
end
