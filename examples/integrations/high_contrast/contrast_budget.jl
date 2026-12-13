# Independent nonlinear propagation through AOS, with statistical products from AOC.
include("dark_hole.jl")
using AdaptiveOpticsCalibration.ContrastBudgets
include("../vector_vortex_and_fiber.jl")
using AdaptiveOpticsSim.AlgorithmGraphs: step_graph!, reset_graph!, graph_output

function segment_basis()
    x = [(i - (n+1)/2)/n for i in 1:n, j in 1:n]
    modes = zeros(n^2,12)
    j = 1
    for cy in (-0.25,0.25), cx in (-0.25,0.25)
        u, v = 4 .* (x .- cx), 4 .* (x' .- cy)
        segment = (abs.(u) .< 1) .& (abs.(v) .< 1)
        modes[:,j:j+2] .= hcat(vec(segment), vec(u .* segment), vec(v .* segment))
        j += 3
    end
    return modes
end

function budget_channel(λ, modes)
    pupil = entrance(λ)
    pitch = λ/D
    focus = Optics.MatrixFourierPlan(pupil; dimensions=(n,n), sampling=(pitch,pitch),
        center=(-pitch/2,-pitch/2))
    train = prepare_optical_train(pupil, Optics.PerfectCoronagraphPlan(pupil, ones(n,n)), focus)
    image = ElectricField(pupil,train)
    q = ((1,0),(0,1),(2,1),(-2,-1),(1,-2),(-1,2))
    samples = [CartesianIndex(n÷2+1+i,n÷2+1+j) for (i,j) in q]
    owner = Optics.prepare_field_response(pupil,train,Optics.OPDPerturbation)
    result = Optics.linearize(owner,modes; max_bytes=n^2*size(modes,2)*sizeof(ComplexF64))
    E = (-im/n) .* field_values(result.reference)[samples]
    G = (-im/n) .* result.response[LinearIndices((n,n))[samples],:]
    return (; λ, pupil, train, image, samples, E, G)
end

function nonlinear_contrast(channels, weights, opd)
    contrast = 0.0
    k = 1
    for channel in channels
        pupil = field_values(channel.pupil)
        @. pupil = cispi((2/channel.λ) * opd)
        propagate!(channel.image,channel.pupil,channel.train)
        for index in channel.samples
            contrast += weights[k] * abs2(field_values(channel.image)[index]) / n^2
            k += 1
        end
    end
    return contrast
end

function ensemble(channels, weights, modes, commands, scale)
    opd = zeros(n,n)
    values = map(eachcol(commands)) do command
        mul!(vec(opd), modes, command, scale, 0.0)
        nonlinear_contrast(channels,weights,opd)
    end
    return mean(values), std(values)/sqrt(length(values))
end

function residual_budget(channels, weights, modes, statistics, E, G)
    # Project a 1.5 m phase screen onto a demagnified square pupil. A
    # lossless relay preserves OPD. Average each 4×4 patch onto one cell.
    graph = VectorVortexAndFiber.residual_graph(4n,0.08)
    function series()
        frames = map(1:128) do _
            step_graph!(graph)
            screen = reshape(graph_output(graph, Val(:opd)),4,n,4,n)
            vec(mean(screen; dims=(1,3)))
        end
        return modes \ stack(frames)
    end
    commands = series()
    reset_graph!(graph)
    @test commands == series()
    # Set the perturbation strength independently of this particular seed.
    # Retain the measured bias and correlation structure of the time series.
    rms = sqrt(mean(abs2,modes*commands))
    commands .*= 0.003 * minimum(c.λ for c in channels) / (2π*rms)
    μ = vec(mean(commands; dims=2))
    C = cov(commands; dims=2,corrected=false)
    result = process(statistics,FieldStatisticsInputs(E,G,C; weights,mean=μ))
    predicted = result.expected_contrast
    direct = mean(dot(weights,abs2.(E+G*q)) for q in eachcol(commands))
    @test predicted ≈ direct rtol=2e-12
    # These correlated frames describe one finite population. No iid
    # standard error is inferred from them.
    observed = first(ensemble(channels,weights,modes,commands,1.0))
    @test predicted ≈ observed rtol=0.01
    println((; source=:projected_residual, rms_phase=0.003, predicted, observed))
end

function qualify_budget()
    source = joinpath(pkgdir(AdaptiveOpticsCalibration), "test", "reference_high_contrast", "hcipy.toml")
    ref = TOML.parsefile(source)["contrast_budget"]
    table(k) = stack(ref[k]; dims=1)
    modes = segment_basis()
    channels = [budget_channel(λ,modes) for λ in ref["wavelengths_m"]]
    E = vcat(getproperty.(channels,:E)...)
    G = vcat(getproperty.(channels,:G)...)
    @test maximum(abs,E) ≤ 2e-14
    @test G ≈ complex.(table("response_real"),table("response_imag")) rtol=2e-12
    weights, C = ref["weights"], table("covariance")
    @test sqrt(sum((modes*C).*modes)/n^2)*2π/minimum(ref["wavelengths_m"]) ≈ 0.03
    specification = ContrastSpecification(size(G)...)
    statistics = prepare(ModalFieldStatistics(), specification)
    residual_budget(channels,weights,modes,statistics,E,G)
    sensitivity = process(prepare(ContrastSensitivity(), specification),
        ContrastSensitivityInputs(E,G,weights))
    M = sensitivity.pastis_matrix
    @test M ≈ table("pastis_matrix") rtol=2e-12
    count = size(modes,2)
    allocation = prepare(ModeToleranceAllocation(),ModeToleranceSpecification(count))
    σ = process(allocation, ModeToleranceInputs(diag(M),fill(1/count,count),1e-6)).standard_deviation
    @test dot(diag(M),σ.^2) ≈ 1e-6
    println("Independent piston, tip, tilt allowances (nm OPD) ", σ[1:3] .* 1e9)

    # Common random numbers across amplitudes and wavelengths. Julia and
    # NumPy draw different ensembles. Compare using both sampling errors.
    rng = Xoshiro(ref["seed"])
    commands = cholesky(Symmetric(C)).L * randn(rng,count,ref["ensemble_count"])
    for (i,phase) in pairs(ref["rms_phase_radians"])
        scale = phase / 0.03
        predicted = process(statistics,
            FieldStatisticsInputs(E,G,C .* scale^2; weights)).expected_contrast
        measured, sem = ensemble(channels,weights,modes,commands,scale)
        combined = hypot(sem,ref["monte_carlo_standard_error"][i])
        @test abs(measured-ref["monte_carlo_mean"][i]) ≤ 5combined
        within = abs(predicted-measured) ≤ 5sem + 0.01measured
        phase ≤ 0.03 && @test within
        phase == 0.60 && @test !within
        println((; phase, predicted, measured, sem, within))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    @testset "Segment OPD and two-band tolerance allocation" begin
        qualify_budget()
    end
end
