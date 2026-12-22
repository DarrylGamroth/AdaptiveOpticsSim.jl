using AdaptiveOpticsSim, CUDA, LinearAlgebra, Random, Statistics, Test
import FFTW
const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
CUDA.allowscalar(false)
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)

work_bytes(plan::Provider.PreparedInplaceCuFFT) =
    isnothing(plan.workarea) ? 0 : sizeof(plan.workarea)
work_bytes(plan::Provider.AxisCuFFT) = sizeof(plan.spectrum) + sum(work_bytes, plan.plans)

function replay!(values, input, plan, reference)
    stream = CUDA.stream()
    function submit()
        copyto!(values, input)
        Backends.enqueue_fft_plan!(values, plan)
    end
    submit()
    CUDA.synchronize()
    graph = CUDA.capture(submit; stream)
    executable = CUDA.instantiate(graph)
    fill!(values, NaN)
    CUDA.launch(executable, stream)
    CUDA.synchronize()
    err = norm(Array(values) - reference) / norm(reference)
    @test err < (eltype(values) === ComplexF32 ? 3e-5 : 2e-12)
    @test CUDA.@allocated(CUDA.launch(executable, stream)) == 0
    CUDA.synchronize()
    times = map(1:31) do _
        1e6 * @elapsed begin
            CUDA.launch(executable, stream)
            CUDA.synchronize()
        end
    end
    return median(times), err
end

function compare(T, shape, planner, oracle, path)
    host = randn(Xoshiro(411), T, shape)
    reference = oracle(host, (1, 2))
    input = CuArray(host)
    values = copy(input)
    function prepare()
        return Backends.with_fft_tuning(Backends.CUDABackend(); cache_path=path) do
            Backends._plan_workspace_fft!(planner, values, (1, 2))
        end
    end
    selected = prepare()
    hit = prepare()
    @test typeof(hit) === typeof(selected)
    @test Array(values) == host
    native = Provider._plane_fft(planner, values, false)
    axes = Provider._plane_fft(planner, values, true)
    a, ea = replay!(values, input, native, reference)
    b, eb = replay!(values, input, axes, reference)
    c, ec = replay!(values, input, hit, reference)
    @test Array(input) == host
    println(join((T, join(shape, 'x'), planner, hit isa Provider.AxisCuFFT ? "axes" : "native",
        a, b, c, work_bytes(native), work_bytes(axes), max(ea, eb, ec)), ','))
end

println("type,shape,planner,choice,native_us,axes_us,hit_us,native_B,axes_B,error")
CUDA.stream!(CUDA.CuStream(flags=CUDA.STREAM_NON_BLOCKING))
mktempdir() do dir
    path = joinpath(dir, "choices")
    for T in (ComplexF32, ComplexF64), shape in
            ((64, 64), (480, 480), (640, 640), (64, 64, 4), (64, 64, 16), (256, 256, 4)),
            (planner, oracle) in ((Backends.plan_fft_backend!, FFTW.fft),
                (Backends.plan_ifft_backend!, FFTW.ifft), (Backends.plan_bfft_backend!, FFTW.bfft))
        compare(T, shape, planner, oracle, path)
    end
end
