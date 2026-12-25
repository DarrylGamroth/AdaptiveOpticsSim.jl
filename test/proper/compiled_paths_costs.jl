# Compare single-output CPU profiling and replay with the full Fresnel oracle.
function check_compiled_profile_outputs(model, dm, opd, attenuation, expected)
    for product in (:fringed, :unfringed)
        make() = compiled_paths_test_definition(model;
            dm=copy(dm), opd=copy(opd), amplitude=copy(attenuation), products=(product,))
        profile = AlgorithmGraphs.profile_graph_costs(make, make(); warmup=1, samples=3)
        ready = ThreadedGraphExecution(2; scheduling=:ready)
        ranked = ThreadedGraphExecution(2; scheduling=:ranked, profile)
        for execution in (ready, ranked)
            graph = prepare_algorithm_graph(make(); execution)
            owner = AlgorithmGraphs.prepared_graph_node(graph, :optics)
            @test !isnothing(owner.selection) && first(owner.selection) === Val(product)
            fill!(graph_output(graph, product), NaN32)
            step_graph!(graph)
            @test graph_output(graph, product) ≈ expected[product] rtol=40eps(Float32)
        end
        mktempdir() do directory
            verify(g, b) = isapprox(graph_output(g, product), expected[product];
                rtol=40eps(Float32))
            function replay!(graph, budget)
                owner = AlgorithmGraphs.prepared_graph_node(graph, :optics)
                @test first(owner.selection) === Val(product)
                fill!(graph_output(graph, product), NaN32)
                step_graph!(graph)
                return verify(graph, budget)
            end
            options = (; frames=1, cache_dir=directory, workload_key=string(product),
                max_cores=2, max_graph_bytes=2^26)
            result = AlgorithmGraphs.replay_graph_cpu!(replay!, make, make();
                options..., prepare_verify=() -> verify)
            @test !result.cache_hit && isnothing(result.rejected)
            @test length(result.measurements) == 4
            # The generated grid and the equivalent explicit search share a cache key.
            budgets = map(m -> m.budget, result.measurements)
            hit = AlgorithmGraphs.replay_graph_cpu!(replay!, make, make(), budgets;
                options..., prepare_verify=() -> error("unexpected search"))
            @test hit.cache_hit && hit.budget == result.budget && isnothing(hit.rejected)
        end
    end
end

@testset "Compiled optical paths have content-sensitive CPU costs" begin
    mktempdir() do directory
        model = compiled_paths_yaml_fixture(directory)
        for T in (Float32, Float64)
            key(d) = AlgorithmGraphs.graph_node_cost_key(
                CP.CompiledPathsNode{T}, only(d.nodes).config)
            reference = T[0.6 + 0.01i + 0.02j for i in 1:8, j in 1:8]
            dm = T[2e-8sin(i + 2j) for i in 1:8, j in 1:8]
            opd = T[3e-8cos(i - j) for i in 1:8, j in 1:8]
            attenuation = T[0.01i + 0.005j for i in 1:8, j in 1:8]
            amplitude = reference .* exp.(-attenuation)
            make(mask=reference) = compiled_paths_test_definition(model;
                mode="reference_ratio", reference=mask, dm=copy(dm), opd=copy(opd),
                amplitude=copy(amplitude))
            live = make()
            original = key(live)
            @test isequal(original, key(make(copy(reference))))
            # A permutation preserves shape, support and total transmission.
            other = reverse(reference; dims=1)
            @test !isequal(original, key(make(other)))
            log_graph = compiled_paths_test_definition(model; dm, opd, amplitude=attenuation)
            @test !isequal(original, key(log_graph))

            if AdaptiveOpticsSim.Backends._cpu_worker_limit(2) == 2
                fft, blas = FFTW.get_num_threads(), BLAS.get_num_threads()
                try
                    FFTW.set_num_threads(1)
                    BLAS.set_num_threads(1)
                    costs = AlgorithmGraphs.profile_graph_costs
                    profile = costs(make, live; warmup=1, samples=3)
                    @test costs(() -> error("unexpected miss"), make();
                        cached=profile, warmup=1, samples=3) === profile
                    execution = ThreadedGraphExecution(2; scheduling=:ranked, profile)
                    @test_throws ArgumentError prepare_algorithm_graph(make(other); execution)
                    @test_throws ArgumentError costs(() -> make(other), live)
                    graph = prepare_algorithm_graph(live; execution)
                    expected = compiled_paths_synthetic_oracle(model.fixture, dm, opd, attenuation)
                    for product in keys(expected)
                        fill!(graph_output(graph, product), T(NaN))
                    end
                    step_graph!(graph)
                    for product in keys(expected)
                        @test graph_output(graph, product) ≈ expected[product] rtol=40eps(T)
                    end
                    if T === Float32
                        check_compiled_profile_outputs(model, dm, opd, attenuation, expected)
                    end
                finally
                    FFTW.set_num_threads(fft)
                    BLAS.set_num_threads(blas)
                end
            end

            # A profile cannot retain a mutable reference or trust a reused path.
            only(live.nodes).config.reference[1, 1] = zero(T)
            @test !isequal(original, key(live))
            open(model.path, "a") do io
                println(io, "\n# Different artifact at the same path")
            end
            @test !isequal(original, key(make()))
        end
    end
end

@testset "Compiled optical CPU replay validates the reference mask" begin
    mktempdir() do directory
        model = compiled_paths_yaml_fixture(directory)
        function simulate(reference)
            make() = compiled_paths_test_definition(model; mode="reference_ratio",
                reference, amplitude=copy(reference))
            # Equal live and reference amplitudes imply zero extra attenuation.
            expected = compiled_paths_synthetic_oracle(model.fixture,
                zeros(8, 8), zeros(8, 8), zeros(8, 8))
            verify(graph, budget) = isapprox(graph_output(graph, :fringed),
                expected.fringed; rtol=2e-12)
            function replay!(graph, budget)
                step_graph!(graph)
                return verify(graph, budget)
            end
            workers = AdaptiveOpticsSim.Backends._cpu_worker_limit(2)
            candidates = ntuple(i -> AlgorithmGraphs.GraphCPUBudget(workers=i), workers)
            return AlgorithmGraphs.replay_graph_cpu!(replay!, make, make(), candidates;
                prepare_verify=() -> verify, frames=1, workload_key="optical-reference",
                cache_dir=directory, max_cores=workers, max_graph_bytes=2^26)
        end
        reference = ones(8, 8)
        @test !simulate(reference).cache_hit
        @test simulate(copy(reference)).cache_hit
        reference[1, 3] = 0.75
        @test !simulate(reference).cache_hit
    end
end
