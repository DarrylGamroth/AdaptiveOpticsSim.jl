using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.Backends
using BenchmarkTools, LinearAlgebra, Random, SHA, Statistics

const target = only(ARGS)
const block_seconds = parse(Int, get(ENV, "AOS_FRAUNHOFER_BENCH_SECONDS", "10"))
block_seconds > 0 || throw(ArgumentError("AOS_FRAUNHOFER_BENCH_SECONDS must be positive"))
if target == "cuda"
    import CUDA
    @assert CUDA.functional()
    CUDA.allowscalar(false)
elseif target == "amdgpu"
    import AMDGPU
    @assert AMDGPU.functional()
    AMDGPU.allowscalar(false)
elseif target != "cpu"
    error("expected cpu, cuda, or amdgpu")
end

BLAS.set_num_threads(1)
Backends.set_fft_provider_threads!(1)

function prepared_image(selector, ::Type{T}, n, padding) where {T}
    tel = Telescope(resolution=n, diameter=T(6), T=T, backend=selector)
    pupil = PupilFunction(tel; T, backend=selector)
    copyto!(pupil.opd, T(1e-7) .* randn(Xoshiro(37), T, n, n))
    src = Source(band=:custom, wavelength=T(800e-9), photon_irradiance=T(2), T=T)
    return prepare_direct_imaging(pupil, src; zero_padding=padding)
end

function verify(stage)
    image = form_direct_image!(stage)
    model = FraunhoferPropagation(stage.field)
    focal = propagation_output(stage.field, model)
    Optics.propagate!(focal, stage.field, model)
    reference = similar(image.values)
    Optics.intensity!(reference, focal)
    values = Array(image.values)
    # Only the complex-field path rounds the final unit-magnitude phase.
    @assert all(isapprox.(values, Array(reference); rtol=8eps(eltype(values)), atol=0))
    @assert all(isfinite, values) && sum(values) > 0
    println("digest ", eltype(values), " ", size(values, 1), " ",
        bytes2hex(sha256(reinterpret(UInt8, vec(values)))))
end

function measure(stage, block)
    trial = @benchmark form_direct_image!($stage) samples=240 evals=1 seconds=block_seconds
    println("image ", eltype(stage.output.values), " ", block,
        " median_us=", median(trial).time / 1000, " samples=", length(trial.times),
        " host_bytes=", trial.memory, " allocs=", trial.allocs)
end

function prepare_stages(selector)
    return map((Float32, Float64)) do T
        verify(prepared_image(selector, T, 31, 1))
        stage = prepared_image(selector, T, 128, 2)
        verify(stage)
        for _ in 1:20
            form_direct_image!(stage)
        end
        stage
    end
end

function measure_block(stages, block)
    for stage in (isodd(block) ? stages : reverse(stages))
        measure(stage, block)
    end
end

selector = target == "cpu" ? Backends.CPUBackend() :
    target == "cuda" ? Backends.CUDABackend() : Backends.AMDGPUBackend()
if abspath(PROGRAM_FILE) == @__FILE__
    stages = prepare_stages(selector)
    measure_block(stages, 0)
    for block in 1:4
        measure_block(stages, block)
    end
end
