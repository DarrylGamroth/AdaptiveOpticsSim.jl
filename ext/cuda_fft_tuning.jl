# Keys describe the operator and execution environment. Never serialize a
# cuFFT handle, pointer, graph binding or optical array.
const _fft_header = "AOS CUDA FFT strategies 1"

function _fft_key(values, operator="fresnel-pair-v2")
    device = CUDA.device(values)
    driver = CUDA.has_nvml() ? CUDA.NVML.driver_version() : :unknown
    return join((operator, CUDA.uuid(device), CUDA.capability(device),
        driver, CUDA.driver_version(), CUDA.runtime_version(), CUDA.cuFFT.version(),
        pkgversion(CUDA), pkgversion(AdaptiveOpticsSim), VERSION, CUDA.math_mode(),
        eltype(values), size(values), strides(values), UInt(pointer(values)) % 256), '|')
end

# The binary FFT families retain their existing file entries. Only padded
# Pyramid modulation supports packed layouts, including in graph keys.
const _FFTLayout = Union{Bool,PackedForwardPyramidFFT,DxPyramidFFT}
const _LayoutMap = Dict{String,_FFTLayout}
_supports_endpoints(key) = startswith(key, "pyramid-store-v4-")
_supports_mask_store(key) = _supports_endpoints(key) || startswith(key, "pyramid-store-v3-")
_supports_packing(key) = _supports_mask_store(key) || startswith(key, "pyramid-padded-v2-")
_layout_name(p::DxPyramidFFT) = p == DxSingle ? "dx1" : "dx4"
_layout_name(axes::Bool) = axes ? "axes" : "native"
function _layout_name(p::PackedForwardPyramidFFT)
    p == PackedColumns && return "packed"
    p == FusedMask && return "fused"
    p == FusedMaskLoad && return "fused-load"
    p == FusedMaskIntensity && return "fused-intensity"
    return "fused-endpoints"
end

# Use the same search space for synthetic operator timing, captured graph
# replay and cache validation. Old mask-only keys remain readable.
function _packed_layouts(key)
    startswith(key, "pyramid-store-v4-dx14-") &&
        return (instances(PackedForwardPyramidFFT)..., DxSingle, DxFour)
    startswith(key, "pyramid-store-v4-dx1-") &&
        return (instances(PackedForwardPyramidFFT)..., DxSingle)
    _supports_endpoints(key) && return instances(PackedForwardPyramidFFT)
    _supports_mask_store(key) && return (PackedColumns, FusedMask)
    _supports_packing(key) && return (PackedColumns,)
    return ()
end

function _read_layout(key, value)
    value == "axes" && return true
    value == "native" && return false
    operator = startswith(key, "graph-") ? last(split(key, '|'; limit=3)) : key
    for layout in _packed_layouts(operator)
        value == _layout_name(layout) && return layout
    end
    throw(ArgumentError("invalid CUDA strategy"))
end

struct _FFTChoices
    lock::ReentrantLock
    axes::_LayoutMap
    changed::Base.RefValue{Bool}
end

function _read_choices(path)
    choices = _FFTChoices(ReentrantLock(), _LayoutMap(), Ref(false))
    if islink(path) || (ispath(path) && !isfile(path))
        throw(ArgumentError("expected a regular CUDA strategy file at $path"))
    end
    isfile(path) || return choices
    open(path) do io
        readline(io) == _fft_header || throw(ArgumentError("invalid CUDA strategy header"))
        for line in eachline(io)
            fields = split(line, '\t')
            length(fields) == 2 && !isempty(fields[1]) &&
                !haskey(choices.axes, fields[1]) ||
                throw(ArgumentError("invalid or duplicate CUDA strategy"))
            choices.axes[fields[1]] = _read_layout(fields...)
        end
    end
    return choices
end

function _save_choices(path, choices)
    mktemp(dirname(path)) do temp, io
        println(io, _fft_header)
        for key in sort!(collect(keys(choices.axes)))
            println(io, key, '\t', _layout_name(choices.axes[key]))
        end
        close(io)
        Base.rename(temp, path)
    end
end

struct _GraphLayouts
    lock::ReentrantLock
    requested::_LayoutMap
    observed::_LayoutMap
end

const _tune_ffts = Backends.ScopedValue{Union{Nothing,Bool,_FFTChoices,_GraphLayouts}}(nothing)

function Backends.with_fft_tuning(f, ::Backends.CUDABackend;
        cache_path::Union{Nothing,AbstractString}=nothing)
    isnothing(cache_path) && return Backends.with(f, _tune_ffts => true)
    path = abspath(cache_path)
    choices = _read_choices(path)
    result = Backends.with(f, _tune_ffts => choices)
    @lock choices.lock begin
        choices.changed[] && _save_choices(path, choices)
    end
    return result
end

_select_fresnel(values, ::Nothing) = Optics._native_fresnel_fft(values)
_select_fresnel(values, ::Bool) = _tune_fresnel(values)

function _cached_layout(build, measure, choices, key)
    @lock choices.lock begin
        if haskey(choices.axes, key)
            return build(choices.axes[key])
        end
        plan, axes = measure()
        choices.axes[key] = axes
        choices.changed[] = true
        return plan
    end
end

function _select_fresnel(values, choices::Union{_FFTChoices,_GraphLayouts})
    build(axes) = axes ? _axis_fresnel_fft(values) : Optics._native_fresnel_fft(values)
    function measure()
        plan = _tune_fresnel(values)
        return plan, _uses_axes(plan)
    end
    return _cached_layout(build, measure, choices, _fft_key(values))
end

_uses_axes(::Backends._TransposedFFT) = true
_uses_axes(::Optics._NativeFresnelFFT) = false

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
function _choose_fft!(run!, native, transposed, samples=7)
    a, b = zeros(samples), zeros(samples)
    for i in eachindex(a)
        if isodd(i)
            a[i] = run!(native)
            b[i] = run!(transposed)
        else
            b[i] = run!(transposed)
            a[i] = run!(native)
        end
    end
    middle = div(samples, 2) + 1
    return sort!(b)[middle] < sort!(a)[middle]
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
    return _select_fresnel(values, _tune_ffts[])
end

# Both cuFFT layouts launch the same kernel specialization. Preserve the
# non-conjugating transpose even when the transfer is asymmetric.
Optics._hadamard_layout(weights::CuMatrix) = (weights, false)
Optics._hadamard_layout(weights::Transpose{<:Complex,<:CuMatrix}) = (parent(weights), true)

# A hit compiles only the chosen layout. Cover both first-use orders on
# the host without creating a context, a plan or device storage.
if Base.generating_output()
    for T in (ComplexF32, ComplexF64), rank in (1, 2)
        A = CuMatrix{T,CUDA.DeviceMemory}
        forward = CUDA.cuFFT.CuFFTPlan{T,T,CUDA.cuFFT.CUFFT_FORWARD,true,2,rank}
        inverse = CUDA.cuFFT.CuFFTPlan{T,T,CUDA.cuFFT.CUFFT_INVERSE,true,2,rank}
        F = PreparedInplaceCuFFT{forward,Nothing,Nothing}
        B = PreparedInplaceCuFFT{inverse,Nothing,Nothing}
        IFFT = PreparedInplaceCuFFT{inverse,Nothing,real(T)}
        fft = if rank == 1
            precompile(_axis_fresnel_fft, (A,))
            Backends._TransposedFFT{A,Tuple{F,F},Tuple{B,IFFT}}
        else
            precompile(AbstractFFTs.plan_bfft!, (A, Dims{2}))
            precompile(Optics._native_fresnel_fft, (A,))
            precompile(Optics._prepare_fresnel_fft, (A,))
            Optics._NativeFresnelFFT{F,IFFT}
        end
        precompile(AbstractFFTs.ScaledPlan, (inverse, real(T)))
        precompile(Backends._prepare_inplace_fft,
            (AbstractFFTs.ScaledPlan{T,inverse,real(T)},))
        precompile(Optics._enqueue_fresnel!, (A, A, fft))

        # CUDA.jl can drain retired resources when acquiring a new plan.
        # Compile these callbacks without executing them. The optional
        # hints depend on CUDA.jl's internal resource types.
        if isdefined(CUDA.CUDACore, :release_now) && isdefined(CUDA.CUDACore, :ReleaseAction)
            for plan in (forward, inverse)
                precompile(CUDA.unsafe_free!, (plan,))
                action = CUDA.CUDACore.ReleaseAction{typeof(CUDA.unsafe_free!),plan}
                precompile(CUDA.CUDACore.release_now, (action,))
            end
        end
    end
    if isdefined(CUDA.CUDACore, :release_now)
        for resource in (CUDA.CuGraph, CUDA.CuGraphExec)
            precompile(CUDA.CUDACore.release_now, (resource,))
        end
    end
    if isdefined(CUDA.CUDACore, :return_handle!) && isdefined(CUDA.cuFFT, :idle_handles)
        for rank in (1, 2)
            key = Tuple{CUDA.CuContext,DataType,DataType,Dims{2},Dims{rank}}
            precompile(hash, (key, UInt))
            precompile(isequal, (key, key))
            precompile(CUDA.CUDACore.return_handle!,
                (typeof(CUDA.cuFFT.idle_handles), key, CUDA.cuFFT.cufftHandle))
        end
    end
end
