isdefined(Main, :with_loop) || include("loop.jl")

function layer(system)
    result = only(system.graph.nodes.atmosphere.owner.atmosphere.layers)
    @assert isnothing(result.low_frequency) && result.state.initialized
    @assert result.params.wind_velocity_x ≈ 10 && iszero(result.params.wind_velocity_y)
    return result
end

# The frozen screen spans three telescope diameters at every resolution.
# Sample the same continuous, piecewise bilinear screen at cell centers.
function sample_screen!(dest, src)
    m, n = size(src, 1), size(dest, 1)
    @assert size(dest) == (n, n) && size(src) == (m, m) && n <= m
    coords = [((i - 0.5) * m / n + 0.5) for i in 1:n]
    lo = floor.(Int, coords)
    hi = min.(m, lo .+ 1)
    weight = coords .- lo
    for j in 1:n, i in 1:n
        x, y = weight[i], weight[j]
        lower = (1 - x) * src[lo[i], lo[j]] + x * src[hi[i], lo[j]]
        upper = (1 - x) * src[lo[i], hi[j]] + x * src[hi[i], hi[j]]
        dest[i, j] = (1 - y) * lower + y * upper
    end
    return dest
end

function match_screen!(system, reference, n, master, first_pass)
    coarse, fine = layer(system), layer(reference)
    a = coarse.generator.state.phase_rad
    b = fine.generator.state.phase_rad
    @assert size(a) == (3n, 3n) && size(b) == (1440, 1440)
    @assert n * coarse.params.sampling_m ≈ 480 * fine.params.sampling_m
    @assert coarse.generator.params.opd_per_radian == fine.generator.params.opd_per_radian
    # FFTW can choose different plans across preparations. Freeze each
    # Float32 realization once and restore it before the first time step.
    if first_pass
        copyto!(master, b)
    else
        @assert isapprox(master, b; rtol=1e-5)
        copyto!(b, master)
    end
    n == 480 && @assert isapprox(a, b; rtol=1e-5)
    sample_screen!(a, b)
    return bytes2hex(sha256(reinterpret(UInt8, vec(b))))
end

# Score the realized control history on the same 480-sample aperture and
# atmosphere. Replay exactly the production nodes preceding the Pyramid.
function score!(reference, commands)
    nodes = reference.graph.nodes
    @assert keys(nodes) == (:atmosphere, :woofer, :tweeter, :tiptilt_response,
        :tiptilt, :woofer_composition, :tweeter_composition, :tiptilt_composition,
        :pyramid, :detector, :frame_layout)
    for node in values(nodes)[1:8]
        AG.enqueue_graph_node!(node.owner)
    end
    # Adopt after exposure. The next step consumes these commands.
    for key in keys(commands)
        copyto!(AG.graph_input(reference.graph, key), commands[key])
    end
end

function trajectory(n, seed, steps, master, first_pass)
    return with_loop(n, seed) do system, controller, limits, constraints
        reference = plant(480, seed)
        digest = match_screen!(system, reference, n, master, first_pass)
        valid, fine = aperture(system), aperture(reference)
        frames = map(1:steps) do index
            timing = cycle!(system, controller, limits, constraints)
            @assert timing.sequence == index
            score!(reference, AG.hil_command_buffer(system.boundary))
            if n == 480
                for port in (:atmosphere_opd, :woofer_opd, :tweeter_opd, :tiptilt_opd, :pupil_opd)
                    @assert AG.graph_output(system.graph, port) == AG.graph_output(reference.graph, port)
                end
            end
            incident = rms_nm(reference, :atmosphere_opd, fine)
            residual = rms_nm(reference, :pupil_opd, fine)
            measured = rms_nm(system, :pupil_opd, valid)
            @assert all(isfinite, (incident, residual, measured))
            return (; incident, residual, measured, timing.clipped)
        end
        @assert AG.model_time_sequence(system.driver) == steps
        @assert frames[1].incident == frames[1].residual
        tail = frames[(steps ÷ 2 + 1):end]
        incident = mean(f -> f.incident, tail)
        residual = getproperty.(tail, :residual)
        @assert 0 < mean(residual) < incident
        values = (incident, mean(residual), quantile(residual, 0.95), maximum(residual),
            mean(f -> f.measured, tail), mean(residual) / incident)
        result = join((seed, n, steps, round.(values; sigdigits=9)...,
            sum(f -> f.clipped, frames), digest), ',')
        println(result)
        flush(stdout)
        return result
    end
end

function run_pairing()
    mkpath(joinpath(work, "paired"))
    # Self-test the center convention and both axes on an affine field.
    x = ((1:12) .- 0.5) ./ 12
    y = ((1:8) .- 0.5) ./ 8
    @assert sample_screen!(zeros(8, 8), x .+ 2 .* x') ≈ y .+ 2 .* y'
    seeds = (1, 11, 21, 31)
    @assert sizes == [240, 360, 480] || sizes == [480]
    masters = [Matrix{Float32}(undef, 1440, 1440) for _ in seeds]
    for n in sizes
        GC.gc()
        rows = Vector{String}(undef, length(seeds))
        Threads.@threads :static for index in eachindex(seeds)
            rows[index] = trajectory(n, seeds[index], 128, masters[index], n == first(sizes))
        end
        file = length(sizes) == 1 ? joinpath(work, "repeat-480.csv") :
            joinpath(work, "paired", "paired-$n.csv")
        open(file, "w") do io
            println(io, "seed,pupil,frames,incident_nm,residual_nm,p95_nm,max_nm," *
                "native_residual_nm,ratio,constraint_entries,screen_sha256")
            foreach(row -> println(io, row), rows)
        end
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && run_pairing()
