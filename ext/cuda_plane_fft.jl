# A standalone transform must return to the caller's original orientation.
# Unlike a paired operator it pays for both transposes on every transform.
struct AxisCuFFT{A,P}
    spectrum::A
    plans::P
end

const PlanePlanner = Union{typeof(Backends.plan_fft_backend!),
    typeof(Backends.plan_ifft_backend!),typeof(Backends.plan_bfft_backend!)}

_plane_key(::typeof(Backends.plan_fft_backend!)) = "plane-forward-v1"
_plane_key(::typeof(Backends.plan_ifft_backend!)) = "plane-inverse-v1"
_plane_key(::typeof(Backends.plan_bfft_backend!)) = "plane-backward-v1"

function _plane_fft(planner, values, axes)
    if !axes
        return Backends._prepare_inplace_fft(planner(values, (1, 2)))
    end
    nx, ny, batch... = size(values)
    spectrum = similar(values, (ny, nx, batch...))
    normalized = planner === Backends.plan_ifft_backend!
    axis = normalized ? Backends.plan_bfft_backend! : planner
    first = axis(values, (1,))
    second = axis(spectrum, (1,))
    scale = normalized ? inv(real(eltype(values))(nx * ny)) : nothing
    return AxisCuFFT(spectrum, (_prepare_cufft(first, nothing), _prepare_cufft(second, scale)))
end

function Backends.enqueue_fft_plan!(values::CuArray, fft::AxisCuFFT)
    style = Backends.execution_style(values)
    Backends._transform_transposed!(fft.spectrum, values, fft.plans, style,
        Backends.launch_kernel_async!, Backends.enqueue_fft_plan!)
    Backends._transpose_fft_planes!(style, values, fft.spectrum, Backends.launch_kernel_async!)
    return values
end

Backends.execute_fft_plan!(values::CuArray, fft::Union{PreparedInplaceCuFFT,AxisCuFFT}) =
    Backends.enqueue_fft_plan!(values, fft)

function _plane_trial!(scratch, input, fft, events)
    copyto!(scratch, input)
    CUDA.record(first(events))
    Backends.enqueue_fft_plan!(scratch, fft)
    CUDA.record(last(events))
    CUDA.synchronize(last(events))
    return CUDA.elapsed(events...)
end

function _trial_input!(input)
    T = real(eltype(input))
    indices = reshape(Base.OneTo(length(input)), size(input))
    input .= complex.(sin.(T.(indices)), cos.(T.(indices) ./ 3))
    return input
end

function _tune_plane(planner, values)
    native = _plane_fft(planner, values, false)
    transposed = _plane_fft(planner, values, true)
    input, scratch = _trial_input!(similar(values)), similar(values)
    events = (CUDA.CuEvent(), CUDA.CuEvent())
    trial!(fft) = _plane_trial!(scratch, input, fft, events)
    trial!(native)
    reference = copy(scratch)
    trial!(transposed)
    isapprox(scratch, reference; rtol=eltype(values) === ComplexF32 ? 3e-5 : 2e-12) ||
        error("CUDA plane FFT strategies disagree")
    axes = _choose_fft!(trial!, native, transposed)
    return axes ? transposed : native, axes
end

function Backends._plan_workspace_fft!(planner::PlanePlanner,
        values::CuArray{T,N,CUDA.DeviceMemory}, dims...) where {T<:Union{ComplexF32,ComplexF64},N}
    option = _tune_ffts[]
    planes = (N == 2 && isempty(dims)) || (N in (2, 3) && dims == ((1, 2),))
    if isnothing(option) || !planes || isempty(values)
        return planner(values, dims...)
    end
    option === true && return first(_tune_plane(planner, values))
    return _cached_layout(axes -> _plane_fft(planner, values, axes),
        () -> _tune_plane(planner, values), option, _fft_key(values, _plane_key(planner)))
end
