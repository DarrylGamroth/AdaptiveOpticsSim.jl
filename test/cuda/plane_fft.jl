module CUDAPlaneFFTTests

using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, AdaptiveOpticsSim.AlgorithmGraphs
using CUDA, LinearAlgebra, Random, Test
import FFTW
include("../optical_train_graph.jl")
const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
const backend_cuda = Backends.CUDABackend()
CUDA.allowscalar(false)

@testset "CUDA plane layouts" begin
    mktempdir() do dir
        path = joinpath(dir, "choices")
        cached(f) = Backends.with_fft_tuning(f, backend_cuda; cache_path=path)
        for T in (ComplexF32, ComplexF64), shape in ((31, 46), (33, 19, 3))
            input = randn(Xoshiro(411), T, shape)
            values = CuArray(input)
            dims = length(shape) == 2 ? () : ((1, 2),)
            for (planner, oracle) in ((Backends.plan_fft_backend!, FFTW.fft),
                    (Backends.plan_ifft_backend!, FFTW.ifft),
                    (Backends.plan_bfft_backend!, FFTW.bfft))
                prepare() = Backends._plan_workspace_fft!(planner, values, dims...)
                reference = oracle(input, (1, 2))
                copyto!(values, input)
                native = prepare()
                @test !(native isa Provider.AxisCuFFT)
                tuned = cached(prepare)
                @test Array(values) == input
                for axes in (true, false)
                    choices = Provider._read_choices(path)
                    key = Provider._fft_key(values, Provider._plane_key(planner))
                    @test haskey(choices.axes, key)
                    choices.axes[key] = axes
                    Provider._save_choices(path, choices)
                    fft = cached() do
                        result = prepare()
                        @test !Provider._tune_ffts[].changed[]
                        result
                    end
                    @test (fft isa Provider.AxisCuFFT) == axes
                    for plan in (fft, tuned), sign in (1, -1)
                        copyto!(values, sign .* input)
                        @test Backends.execute_fft_plan!(values, plan) === values
                        @test Array(values) ≈ sign .* reference rtol=(T === ComplexF32 ? 3e-5 : 2e-12)
                    end
                end
            end
        end
        @test length(readlines(path)) == 13
        values = CUDA.ones(ComplexF64, 64, 64)
        field = train_graph_field(values)
        lens = cached(() -> FraunhoferPropagation(field))
        @test length(readlines(path)) == 14
        @test Array(values) == ones(ComplexF64, 64, 64)
        @test lens.workspace.fft_plan isa Union{Provider.AxisCuFFT, Provider.PreparedInplaceCuFFT}
        cpu = train_graph_field(Array(values))
        model = FraunhoferPropagation(cpu)
        expected = ElectricField(cpu, model)
        Optics.propagate!(expected, cpu, model)
        node = optical_train_node(:lens, lens; input_schema="incident/1",
            output_schema="focal/1")
        definition = algorithm_graph((node,);
            inputs=(graph_input(:light, :lens => :input, field.values),),
            outputs=(graph_output(:field, :lens => :output),))
        graph = cached(() -> prepare_algorithm_graph(definition; target=Backends.compute_device(values)))
        @test captured_graph_node_count(graph) == 1
        for _ in 1:2
            step_graph!(graph)
            @test Array(graph_output(graph, Val(:field))) ≈ expected.values rtol=2e-12
            reset_graph!(graph)
        end
        cached(() -> FresnelPropagation(field; distance_m=45))
        @test length(readlines(path)) == 15
        cached(() -> Backends._plan_workspace_fft!(Backends.plan_fft_backend!, values, (1,)))
        @test length(readlines(path)) == 15
        detector = AdaptiveOpticsSim.Detectors
        image = randn(Xoshiro(411), Float64, 61, 46)
        output = similar(CuArray(image))
        mtf = cached() do
            detector.prepare_pixel_mtf(CuArray(image), ones(65, 50); padding=2, output)
        end
        detector.apply_pixel_mtf!(mtf)
        @test Array(output) ≈ image rtol=2e-12
    end
end

end
