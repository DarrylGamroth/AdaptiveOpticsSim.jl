# AMDGPU resolves HIPRTC from the same installation as HIP and rocFFT.
# Compile at preparation only. No external compiler or writable cache is required.
# Some local ROCm installations match the similarly named builtins first.
function _hiprtc_library()
    path = AMDGPU.libhiprtc
    return joinpath(dirname(path), replace(basename(path), "hiprtc-builtins" => "hiprtc"))
end

const _hiprtc_handle = Base.OncePerProcess{Ptr{Cvoid}}() do
    path = _hiprtc_library()
    isempty(path) && return C_NULL
    handle = AMDGPU.Libdl.dlopen_e(path)
    handle == C_NULL && return C_NULL
    if AMDGPU.Libdl.dlsym_e(handle, :hiprtcCreateProgram) == C_NULL
        AMDGPU.Libdl.dlclose(handle)
        return C_NULL
    end
    return handle
end

_hiprtc_symbol(name) = AMDGPU.Libdl.dlsym(_hiprtc_handle(), name)

struct HIPRTCError <: Exception
    status::Cint
    log::String
end

function _check_hiprtc(status)
    iszero(status) || throw(HIPRTCError(status, ""))
end

function _compile_hip(source, options)
    program = Ref{Ptr{Cvoid}}(C_NULL)
    _check_hiprtc(@ccall $(_hiprtc_symbol(:hiprtcCreateProgram))(
        program::Ref{Ptr{Cvoid}}, source::Cstring, "pyramid.hip"::Cstring, 0::Cint,
        C_NULL::Ptr{Cstring}, C_NULL::Ptr{Cstring})::Cint)
    try
        bytes = Ref{Csize_t}(0)
        status = @ccall $(_hiprtc_symbol(:hiprtcCompileProgram))(program[]::Ptr{Cvoid},
            length(options)::Cint, options::Ptr{Cstring})::Cint
        if !iszero(status)
            _check_hiprtc(@ccall $(_hiprtc_symbol(:hiprtcGetProgramLogSize))(
                program[]::Ptr{Cvoid}, bytes::Ref{Csize_t})::Cint)
            log = zeros(UInt8, bytes[])
            _check_hiprtc(@ccall $(_hiprtc_symbol(:hiprtcGetProgramLog))(
                program[]::Ptr{Cvoid}, log::Ptr{UInt8})::Cint)
            throw(HIPRTCError(status, String(log)))
        end
        _check_hiprtc(@ccall $(_hiprtc_symbol(:hiprtcGetCodeSize))(
            program[]::Ptr{Cvoid}, bytes::Ref{Csize_t})::Cint)
        code = Vector{UInt8}(undef, bytes[])
        _check_hiprtc(@ccall $(_hiprtc_symbol(:hiprtcGetCode))(
            program[]::Ptr{Cvoid}, code::Ptr{UInt8})::Cint)
        return AMDGPU.HIP.HIPModule(code)
    finally
        _check_hiprtc(@ccall $(_hiprtc_symbol(:hiprtcDestroyProgram))(
            program::Ref{Ptr{Cvoid}})::Cint)
    end
end
