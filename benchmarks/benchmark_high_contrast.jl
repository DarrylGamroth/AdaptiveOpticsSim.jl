# Synchronous public calls. Compare the same focal samples as an even-grid FFT.
using AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.Backends
using Statistics, LinearAlgebra

const device = only(ARGS)
if device == "cuda"
    import CUDA
    CUDA.allowscalar(false)
    const storage = CUDA.CuArray
elseif device == "amdgpu"
    import AMDGPU
    AMDGPU.allowscalar(false)
    const storage = AMDGPU.ROCArray
elseif device == "cpu"
    const storage = Array
else
    error("expected cpu, cuda or amdgpu")
end

function prepare_case(field, ::Val{:fft}, m)
    model = FraunhoferPropagation(field)
    return ElectricField(field, model), model
end

function prepare_case(field, ::Val{:mft}, m)
    pitch = 650e-9 / (size(field_values(field),1) * 0.001)
    plan = Optics.MatrixFourierPlan(field; dimensions=(m,m), sampling=(pitch,pitch))
    model = Optics.MatrixFourierPropagation(field, plan)
    return ElectricField(field, model), model
end

function timed_case(field, method::Val{M}, m) where {M}
    complete() = Backends.synchronize_backend!(Backends.execution_style(field_values(field)))
    function prepare()
        case = prepare_case(field,method,m)
        complete()
        return case
    end
    cold = @timed prepare()
    destination, model = cold.value
    run() = propagate!(destination,field,model)
    first_call = @timed run()
    for _ in 1:10
        run()
    end
    # Keep library initialization out of both warmed preparation and execution.
    preparation = median([@elapsed prepare() for _ in 1:5])
    elapsed = [@elapsed run() for _ in 1:101]
    host_bytes = @allocated for _ in 1:100
        run()
    end
    n = size(field_values(field),1)
    # Count dense coefficients, scratch and result. Excludes input and BLAS workspace.
    dense = M == :mft ? (3n*m + m*m)*sizeof(ComplexF32) : missing
    println((; device, n, method=M, m, prepare_first_s=cold.time, run_first_s=first_call.time,
        compile_s=cold.compile_time+first_call.compile_time, prepare_ms=1e3preparation,
        median_us=1e6median(elapsed), p95_us=1e6quantile(elapsed,0.95),
        host_bytes_per_call=host_bytes/100, dense_bytes=dense))
    return Array(field_values(destination))
end

function compare(n)
    a = storage(ComplexF32[cis(0.17i - 0.11j) for i in 1:n,j in 1:n])
    md = OpticalPlaneMetadata(PupilPlane(), a; coordinate_domain=MetricCoordinates(),
        sampling=(0.001,0.001), spectral=MonochromaticChannel(650e-9),
        normalization=DimensionlessNormalization(), spatial_measure=CellIntegratedMeasure(),
        coherence=CoherentFieldCombination())
    field = ElectricField(md,a)
    fft = timed_case(field,Val(:fft),n)
    for m in unique((16, n÷2, n))
        result = timed_case(field,Val(:mft),m)
        r = (n-m)÷2 .+ (1:m)
        # Bound absolute error by incident field norm for near-dark crops.
        @assert norm(result - fft[r,r]) ≤ 3e-5 * norm(fft)
    end
end

BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)
# Include compilation of the typed driver, which happens before its inner
# timing blocks. Package loading is outside both scopes.
initial = @timed Base.invokelatest(compare,64)
println((; device, driver_compile_s=initial.compile_time, driver_wall_s=initial.time))
for n in (128,256,512)
    compare(n)
end
