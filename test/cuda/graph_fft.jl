module CUDAGraphFFTTests

using AdaptiveOpticsSim, Random, Test
import CUDA, FFTW
const Provider = Base.get_extension(AdaptiveOpticsSim, :AdaptiveOpticsSimCUDAExt)
CUDA.allowscalar(false)

function capture(input, inverse)
    values = copy(input)
    forward = Backends._plan_workspace_fft!(Backends.plan_fft_backend!, values)
    backward = inverse ? Backends._plan_workspace_fft!(Backends.plan_ifft_backend!, values) : nothing
    function enqueue!()
        Backends.enqueue_fft_plan!(values, forward)
        values .*= ComplexF64(0.25, 0.75)
        inverse && Backends.enqueue_fft_plan!(values, backward)
        return nothing
    end
    enqueue!()
    CUDA.synchronize()
    stream = CUDA.CuStream(; flags=CUDA.STREAM_NON_BLOCKING)
    graph = CUDA.stream!(stream) do
        CUDA.capture(enqueue!; stream)
    end
    executable = CUDA.instantiate(graph)
    copyto!(values, input)
    CUDA.synchronize()
    return (; values, forward, backward, graph, executable, stream)
end

function replay!(owner)
    CUDA.launch(owner.executable, owner.stream)
    CUDA.synchronize(owner.stream)
end

layout(owner) = (owner.forward isa Provider.AxisCuFFT, owner.backward isa Provider.AxisCuFFT)

# A pair of transposes only pays off together. Either single change is
# slower than native, and flipping every key is worse still.
function interaction_search(n, extra_trials)
    baseline = Dict(string(i) => false for i in 1:n)
    target = copy(baseline)
    target["1"] = target["2"] = true
    visited = Set([baseline])
    result = Provider._search_fft_layouts((; layouts=baseline, time=2), extra_trials) do best, proposal
        @test proposal ∉ visited
        push!(visited, proposal)
        time = proposal == target ? 1 : 3
        return time < best.time ? (; layouts=proposal, time) : best
    end
    return result == target, length(visited)
end

@testset "Interacting graph layouts" begin
    @test interaction_search(4, 0) == (false, 6)
    @test interaction_search(3, 10) == (true, 8)
    @test interaction_search(4, 10) == (true, 16)
    @test interaction_search(5, 25) == (true, 32)
    @test interaction_search(5, 1) == (true, 8)
    @test interaction_search(5, 10) == (true, 17)
    @test last(interaction_search(70, 3)) == 75

    # If three successive flips win, the fourth returns to the already
    # visited uniform layout. That duplicate must not prevent full coverage.
    baseline = Dict(string(i) => false for i in 1:4)
    visited = Set([baseline])
    Provider._search_fft_layouts((; layouts=baseline, time=4), 10) do best, proposal
        @test proposal ∉ visited
        push!(visited, proposal)
        time = all(values(proposal)) ? 5 : count(!, values(proposal))
        return time < best.time ? (; layouts=proposal, time) : best
    end
    @test length(visited) == 16

    # The first pair should exercise the matching forward and inverse
    # transform even if their operator names sort into separate groups.
    baseline = Dict("$op|$side" => false for op in ("fft", "ifft") for side in (32, 64, 96))
    target = merge(baseline, Dict("fft|32" => true, "ifft|32" => true))
    best = Provider._search_fft_layouts((; layouts=baseline), 1) do incumbent, proposal
        return proposal == target ? (; layouts=proposal) : incumbent
    end
    @test best == target
end

@testset "Whole CUDA graph FFT tuning" begin
    mktempdir() do dir
        path = joinpath(dir, "choices")
        backend = Backends.CUDABackend()
        host = randn(Xoshiro(417), ComplexF64, 64, 64)
        input = CUDA.CuArray(host)
        expected = host .* ComplexF64(0.25, 0.75)
        seen = Tuple{Bool,Bool}[]
        resets = Ref(0)
        function build()
            owner = capture(input, true)
            push!(seen, layout(owner))
            return owner
        end
        function restore!(owner)
            copyto!(owner.values, input)
            CUDA.synchronize()
            resets[] += 1
        end
        valid(owner) = isapprox(Array(owner.values), expected; rtol=2e-12)
        tune(key) = Backends.prepare_fft_graph(build, replay!, valid, backend;
            reset! = restore!, cache_path=path, graph_key=key, extra_trials=10)
        @test_throws ArgumentError Backends.prepare_fft_graph(build, replay!, valid,
            backend; extra_trials=-1)
        @test_throws ArgumentError tune("")
        @test_throws ArgumentError Backends.prepare_fft_graph(identity, replay!, valid, backend;
            cache_path=path)
        @test_throws ArgumentError Backends.prepare_fft_graph(() -> nothing, replay!, valid, backend)
        Backends.with_fft_tuning(backend; cache_path=path) do
            Backends._plan_workspace_fft!(Backends.plan_fft_backend!, input)
        end
        operator = Provider._read_choices(path).axes
        cold = tune("pair/v1")
        @test length(seen) == 5
        @test length(unique(seen[1:4])) == 4
        @test resets[] > 0
        @test Array(cold.values) == host
        @test all(pair in Provider._read_choices(path).axes for pair in operator)
        saved = read(path)
        empty!(seen)
        resets[] = 0
        hit = tune("pair/v1")
        @test only(seen) == layout(cold)
        @test resets[] == 0
        @test hit.values !== cold.values
        replay!(hit)
        @test valid(hit)
        @test Array(cold.values) == host
        @test read(path) == saved

        # Reject changed outputs, failed construction and unstable topology
        # without publishing partial results or leaking the scoped policy.
        @test_throws ArgumentError Backends.prepare_fft_graph(build, replay!, _ -> false,
            backend; cache_path=path, graph_key="wrong")
        # Without restoration the first replay is correct but later ones drift.
        @test_throws ArgumentError Backends.prepare_fft_graph(build, replay!, valid, backend;
            cache_path=path, graph_key="drift")
        attempts = Ref(0)
        function unstable()
            attempts[] += 1
            return capture(input, attempts[] == 1)
        end
        @test_throws ArgumentError Backends.prepare_fft_graph(unstable, replay!, valid, backend;
            cache_path=path, graph_key="changed")
        builds = Ref(0)
        function fail_build()
            builds[] += 1
            builds[] == 3 && error("final capture failed")
            return capture(input, false)
        end
        @test_throws ErrorException Backends.prepare_fft_graph(fail_build, replay!, _ -> true,
            backend; reset! = restore!, cache_path=path, graph_key="failure")
        @test builds[] == 3
        @test read(path) == saved
        @test isnothing(Provider._tune_ffts[])

        # The old search and the new budget must not satisfy each other's hits.
        empty!(seen)
        Backends.prepare_fft_graph(build, replay!, valid, backend;
            reset! = restore!, cache_path=path, graph_key="pair/v1")
        @test length(seen) == 5
        empty!(seen)
        tune("pair/v1")
        @test length(seen) == 1

        # Reuse the label with a removed FFT. A subset must miss.
        resets[] = 0
        reference = FFTW.fft(host) .* ComplexF64(0.25, 0.75)
        single = Backends.prepare_fft_graph(() -> capture(input, false), replay!,
            owner -> isapprox(Array(owner.values), reference; rtol=2e-12), backend;
            reset! = restore!, cache_path=path, graph_key="pair/v1", extra_trials=10)
        @test resets[] > 0
        @test Array(single.values) == host
        @test Array(input) == host
    end
end

end
