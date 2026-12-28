# Offline cross-package validation. Pass spiders/optics/generated from the
# instrument repository. The CPU environment needs both packages and FITSIO.
import AdaptiveOpticsCalibration as AOC
import AdaptiveOpticsSim.Optics as O
using FITSIO, LinearAlgebra, Random, SparseArrays, Statistics, Test

const IF = AOC.InfluenceFunctions

function replay!(out, dm, commands)
    for j in axes(commands, 2)
        copyto!(dm.state.coefs, view(commands, :, j))
        O.update_surface!(dm)
        copyto!(view(out, :, j), dm.state.opd_vec)
    end
end

function measure(dm)
    O.update_surface!(dm)
    bytes = @allocated O.update_surface!(dm)
    times = [(@elapsed O.update_surface!(dm)) * 1e6 for _ in 1:101]
    return (; bytes, median_us=median(times), p95_us=quantile(times, 0.95),
        retained_bytes=Base.summarysize(dm.state.modes))
end

# An effective optical ratio is a property of the *combined* response.
# Sample the registered maps at both sites, requiring full interpolation
# support and removing a robust far-field level for each driven command.
function neighbor_ratios(H, centers, pitch, support, inside)
    index = LinearIndices(support)
    pixels = findall(support)
    function response(k, j)
        x, y = centers[:, k]
        a, b = floor(Int, x), floor(Int, y)
        rows = CartesianIndices((a:a+1, b:b+1))
        all(p -> checkbounds(Bool, support, p) && support[p], rows) || return nothing
        return sum(H[index[p], j] * (1-abs(x-p[1])) * (1-abs(y-p[2])) for p in rows)
    end
    ratios = Float64[]
    for j in inside
        center = response(j, j)
        isnothing(center) && continue
        level = median([H[index[p], j] for p in pixels if
            hypot(p[1] - centers[1, j], p[2] - centers[2, j]) > 5pitch])
        for k in inside
            isapprox(norm(centers[:, k] - centers[:, j]), pitch; rtol=1e-5) || continue
            value = response(k, j)
            isnothing(value) && continue
            push!(ratios, (value - level) / (center - level))
        end
    end
    @test !isempty(ratios) && all(isfinite, ratios)
    return (; pairs=length(ratios), quartiles=quantile(ratios, [0.25, 0.5, 0.75]))
end

function validate(root)
    BLAS.set_num_threads(1)
    load(name) = FITS(f -> read(f[1]), joinpath(root, "dm-$name.fits"), "r")
    H = load("influences")
    coords = load("coordinates")
    healthy = vec(load("healthy")) .!= 0
    support = load("support") .!= 0
    n = size(support, 1)
    @assert size(H) == (n^2, length(healthy))
    @assert all(iszero, view(H, :, .!healthy))
    # PROPER sample center and [y,x] storage. No rescaling of metres OPD.
    centers = fld(n, 2) + 1 .+ (n/2) .* Float64.(coords[[2, 1], :])
    pitch = minimum(norm(centers[:, i] - centers[:, 1]) for i in 2:size(centers, 2))
    inside = findall(i -> healthy[i] && all(x -> 1 <= x <= n, centers[:, i]) &&
        support[round.(Int, centers[:, i])...], eachindex(healthy))
    train = support .& [mod(fld(i-1, 4) + 2 * fld(j-1, 4), 5) != 0 for i in 1:n, j in 1:n]
    valid = findall(vec(support .& .!train))
    # Poison the withheld observations before *both* fits, including gain estimation.
    data = copy(H)
    data[.!vec(train), :] .= NaN
    # Estimate the background far from each training poke before stacking.
    samples = findall(train)
    index = LinearIndices(train)
    offsets = [median([data[index[p], j] for p in samples if
        hypot(p[1] - centers[1, j], p[2] - centers[2, j]) > 5pitch]) for j in inside]
    gains = [maximum(view(data, vec(train), j)) for j in inside] .- offsets
    template = AOC.prepare(IF.EmpiricalTemplate(ceil(Int, 6pitch)), (centers[:, inside], train))
    stock = AOC.process(template, (view(data, :, inside), gains, offsets))
    basis = O.empirical_influence_basis(stock.kernel, centers; support)
    topology = O.SampledActuatorTopology(coords; T=Float32)
    tel = O.Telescope(; resolution=n, diameter=1, T=Float32)
    mirror(modes) = O.DeformableMirror(tel; topology, T=Float32,
        influence_model=O.MeasuredInfluenceFunctions(modes))
    commands = 0.01f0 .* randn(Xoshiro(713), Float32, length(healthy), 32)
    commands[.!healthy, :] .= 0
    frames = H * commands
    output = similar(frames)
    measured = mirror(H)
    replay!(output, measured, commands)
    @test output ≈ frames rtol=5e-6
    println((; measured=measure(measured), samples=length(valid), sites=length(inside)))
    println(neighbor_ratios(H, centers, pitch, support, inside))
    scores = Float64[]
    for radius in (0.0, 2.3pitch)
        pattern = sparse([healthy[j] && norm(centers[:, k] - centers[:, j]) <= radius
            for k in eachindex(healthy), j in eachindex(healthy)])
        plan = AOC.prepare(IF.LocalCoupling(; rtol=1e-5, fit_piston=true), (basis, pattern, vec(train)))
        fit = AOC.process(plan, data)
        @test all(iszero, fit.rank[.!healthy])
        @test all(>(0), fit.rank[healthy])
        map = O.prepare_empirical_influences(stock.kernel, centers, fit.coupling;
            support, piston=fit.piston, T=Float32)
        dm = mirror(map)
        replay!(output, dm, commands)
        predicted = Matrix(basis * fit.coupling)
        predicted .+= vec(support) .* transpose(fit.piston)
        reference = predicted * Float64.(commands)
        roundoff = norm(output - reference) / norm(reference)
        @test roundoff < 1e-5
        @test map' * frames[:, 1] ≈ predicted' * frames[:, 1] rtol=1e-5
        pokes = norm(predicted[valid, :] - H[valid, :]) / norm(H[valid, :])
        combinations = norm(output[valid, :] - frames[valid, :]) / norm(frames[valid, :])
        rms_nm = 1e9 * sqrt(mean(abs2, output[valid, :] - frames[valid, :]))
        println((; radius, terms=nnz(fit.coupling), pokes, combinations, rms_nm,
            roundoff, cost=measure(dm)))
        println(neighbor_ratios(predicted, centers, pitch, support, inside))
        push!(scores, pokes, combinations)
    end
    @test scores[3] < scores[1]
    @test scores[4] < scores[2]
end

validate(only(ARGS))
