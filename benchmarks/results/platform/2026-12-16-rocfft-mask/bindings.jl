# Probe borrowed pointers without ever submitting a dangling address.
include("masked_inverse.jl")
using Test
using AMDGPU: ROCArray

# Recreate the early prototype's ownership boundary without executing it.
# The device allocations and execution info survive, but no host tables do.
Base.@noinline function detached_tables(field, mask)
    op = masked_inverse(field, mask)
    tables = map(WeakRef, (op.load, op.store, op.context))
    return (; op.plan, op.data, op.source), tables
end

function check_bindings()
    impulse = zeros(ComplexF32, 64, 5, 3)
    impulse[1, :, :] .= 1
    field = ROCArray(impulse)
    mask = ROCArray(fill(2f0 + 0f0im, 64, 5))
    detached, tables = detached_tables(field, mask)
    GC.@preserve detached begin
        GC.gc(true)
        @test all(ref -> isnothing(ref.value), tables)
    end

    inverse = masked_inverse(field, mask)
    other = ROCArray(fill(3f0 + 0f0im, 64, 5))
    data = ROCArray([MaskData(pointer(other), Csize_t(length(other)))])
    identity_load = Ref{Ptr{Cvoid}}(C_NULL)
    negate_store = Ref{Ptr{Cvoid}}(C_NULL)
    AMDGPU.prepare_state()
    status = @ccall mask_library.probe_callbacks(identity_load::Ref{Ptr{Cvoid}},
        negate_store::Ref{Ptr{Cvoid}})::Cint
    iszero(status) || error("HIP callback lookup failed ($status)")

    # The unnormalized inverse of a unit impulse is one everywhere.
    # Substitute one valid table entry at a time, without re-registering.
    # Restore it only after the device has finished using it.
    function check!(slot, value, expected)
        saved = slot[]
        try
            slot[] = value
            copyto!(field, impulse)
            Backends.enqueue_fft_plan!(field, inverse)
            AMDGPU.synchronize()
            @test all(==(expected), Array(field))
        finally
            slot[] = saved
        end
    end
    GC.@preserve data other begin
        GC.gc(true)
        check!(inverse.context, inverse.context[], 2)
        check!(inverse.context, pointer(data), 3)
        check!(inverse.load, identity_load[], 1)
        check!(inverse.store, negate_store[], -2)
        check!(inverse.context, inverse.context[], 2)
    end
end

@testset "rocFFT callback tables" begin
    AMDGPU.allowscalar(false)
    device = Backends.compute_device(AMDGPU.zeros(Float32, 1))
    context = Backends._prepare_device_execution_context(device)
    Backends._with_prepared_device_execution_context(check_bindings, context)
end
