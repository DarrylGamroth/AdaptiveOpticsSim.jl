"""
    OpticalInterface(; films=(), ideal=false, tilt_rad=(0, 0), curvature_per_m=0,
        aperture=nothing, pattern=nothing, blocked_reflection=0, opd_m=nothing)

A sequential surface between adjacent media. Films run from entrance to exit.
An ideal clear region has unit transmission and no reflection. The height in
the nominal propagation direction is αₓx + αᵧy + c(x²+y²)/2. At every visit,
`aperture` attenuates both ports. The amplitude fraction `pattern` sees the
coating, the complement reflects with `blocked_reflection` and transmits zero.
Both real maps lie in [0,1]. The live `opd_m` matrix adds one thin-screen OPD
per visit on either port. Supply the realized optical delay, including any
mirror displacement factor. All maps use the input grid.
"""
struct OpticalInterface{F,A,P,S}
    films::F
    ideal::Bool
    tilt_rad::NTuple{2,Float64}
    curvature_per_m::Float64
    aperture::A
    pattern::P
    blocked_reflection::ComplexF64
    opd_m::S
end

function OpticalInterface(; films=(), ideal::Bool=false, tilt_rad=(0, 0),
        curvature_per_m=0, aperture=nothing, pattern=nothing, blocked_reflection=0,
        opd_m=nothing)
    ideal && !isempty(films) && throw(ArgumentError("ideal interfaces cannot have films"))
    tilt = convert(NTuple{2,Float64}, tilt_rad)
    curvature = Float64(curvature_per_m)
    all(isfinite, tilt) && isfinite(curvature) || throw(ArgumentError("invalid surface geometry"))
    reflection = ComplexF64(blocked_reflection)
    abs(reflection) <= 1 || throw(ArgumentError("blocked reflection must be passive"))
    isnothing(pattern) && !iszero(reflection) && throw(ArgumentError("missing pattern"))
    stack = Tuple(films)
    return OpticalInterface(stack, ideal, tilt, curvature, aperture, pattern, reflection, opd_m)
end

struct _GhostAction{T}
    face::Int
    reflection::Bool
    weight::Complex{T}
    map::Union{Nothing,Matrix{Complex{T}}}
    power::Float64
end

struct _GhostStep
    action::Int
    source::Int
    target::Int
    gap::Int
    output::Int
end

struct _GhostPath
    bounces::FixedSizeVectorDefault{Int}
    passes::FixedSizeVectorDefault{Int}
    power_bound::Float64
    phase_m::Float64
    group_m::Float64
end

struct _GhostPlan{T,R}
    wavelength_m::Float64
    output_pitch_m::Float64
    ledger::FixedSizeVectorDefault{_GhostPath}
    search::R
    steps::FixedSizeVectorDefault{_GhostStep}
    actions::FixedSizeVectorDefault{_GhostAction{T}}
    transfers::FixedSizeVectorDefault{Matrix{Complex{T}}}
    carriers::FixedSizeVectorDefault{Complex{T}}
    interpolation::Union{Nothing,Matrix{Complex{T}}}
end

struct _GhostWorkspace{T,F}
    fft::F
    slots::FixedSizeVectorDefault{Matrix{Complex{T}}}
    phasors::FixedSizeVectorDefault{Union{Nothing,Matrix{Complex{T}}}}
    intermediate::Union{Nothing,Matrix{Complex{T}}}
    total::Matrix{Complex{T}}
end

"""
Single-writer binding of one host field and live OPD screens to a ghost
propagation plan. `plan.ledger` follows `envelopes`, with the direct beam
first. The matrices in `envelopes` exclude the bulk phase carried by
`plan.ledger[k].phase_m`. `image` is the coherent relative intensity.
"""
struct PreparedGhostPaths{T,P<:_GhostPlan,W<:_GhostWorkspace}
    plan::P
    input::Matrix{Complex{T}}
    screens::FixedSizeVectorDefault{Union{Nothing,Matrix{T}}}
    workspace::W
    envelopes::FixedSizeVectorDefault{Matrix{Complex{T}}}
    image::Matrix{T}
end

function _ghost_map(values, dims)
    isnothing(values) && return
    eltype(values) <: Real && backend(values) == CPUBackend() ||
        throw(ArgumentError("surface maps must contain real host samples"))
    Base.require_one_based_indexing(values)
    size(values) == dims || throw(DimensionMismatch("surface map must match input grid"))
    all(x -> 0 <= x <= 1, values) || throw(ArgumentError("invalid amplitude fraction"))
end

_ghost_slope(left, right, backward, reflection) =
    reflection ? (backward ? -2right : 2left) : left - right

function _ghost_height(face, x, y)
    return face.tilt_rad[1] * x + face.tilt_rad[2] * y + face.curvature_per_m * (x^2 + y^2) / 2
end

function _ghost_action(::Type{T}, meta, λ, face, i, left, right, backward, reflection) where {T}
    r, t = face.ideal ? (0.0im, 1.0 + 0.0im) :
        coating_coefficients(left, right, face.films, λ; reverse=backward)
    coefficient = reflection ? r : t
    ax, ay = face.tilt_rad
    c = face.curvature_per_m
    if isnothing(face.aperture) && isnothing(face.pattern) && iszero(ax) && iszero(ay) && iszero(c)
        return _GhostAction{T}(i, reflection, coefficient, nothing, abs2(coefficient))
    end

    # A shifted interface replaces exit material by incident material. In
    # reverse both the index step and the sign of the height change. Reflection
    # instead traverses the extra incident thickness twice.
    slope = _ghost_slope(left, right, backward, reflection)
    weights = Matrix{Complex{T}}(undef, meta.dimensions)
    power = 0.0
    for col in axes(weights, 2), row in axes(weights, 1)
        x, y = _optical_xy(meta, row, col)
        h = _ghost_height(face, x, y)
        stop = isnothing(face.aperture) ? 1.0 : Float64(face.aperture[row, col])
        fraction = isnothing(face.pattern) ? 1.0 : Float64(face.pattern[row, col])
        gain = coefficient * fraction + (reflection ? face.blocked_reflection * (1 - fraction) : 0)
        power = max(power, abs2(stop * gain))
        weights[row, col] = stop * gain * _cube_phasor(slope * h, λ)
    end
    return _GhostAction{T}(i, reflection, 1, weights, power)
end

# Depth-first walk. A reflection uses a new slot and runs before transmission
# overwrites the source. Following parent links retains only successful prefixes.
struct _GhostBranch
    parent::Int
    face::Int
    direction::Int
    order::Int
    power::Float64
    reflect::Bool
end

function _ghost_search(actions, gaps, λ, max_bounces, min_power, max_visits, max_paths)
    n = length(gaps) + 1
    pending = [_GhostBranch(0, 1, 1, 0, 1.0, false)]
    steps = _GhostStep[]
    parents = Int[]
    keep = BitVector()
    ledger = _GhostPath[]
    direct = ones(Int, length(gaps))
    examined = pruned = order_stops = 0
    while !isempty(pending)
        branch = pop!(pending)
        i, d = branch.face, branch.direction
        reflect = branch.reflect
        direction = reflect ? -d : d
        i == 1 && direction == -1 && continue  # exits toward the source
        order = branch.order + reflect
        if order > max_bounces
            order_stops += 1
            continue
        end
        examined += 1
        examined <= max_visits || throw(ArgumentError("ghost search exceeded max_visits"))
        index = 4 * (i - 1) + (d == 1 ? 1 : 3) + reflect
        power = branch.power * actions[index].power
        if order > 0 && (iszero(power) || power < min_power)
            pruned += 1
            continue
        end
        done = i == n && direction == 1
        gap = done ? 0 : (direction == 1 ? i : i - 1)
        push!(steps, _GhostStep(index, branch.order + 1, order + 1, gap, 0))
        push!(parents, branch.parent)
        push!(keep, false)
        if !done
            for bounce in (false, true)
                push!(pending, _GhostBranch(length(steps), i + direction, direction, order, power, bounce))
            end
            continue
        end

        length(ledger) < max_paths || throw(ArgumentError("ghost search exceeded max_paths"))
        passes = zeros(Int, length(gaps))
        bounces = Int[]
        node = length(steps)
        while node != 0
            keep[node] = true
            step = steps[node]
            action = actions[step.action]
            action.reflection && push!(bounces, action.face)
            step.gap != 0 && (passes[step.gap] += 1)
            node = parents[node]
        end
        delay = optical_path_delays(gaps, λ; passes, reference_passes=direct)
        push!(ledger, _GhostPath(FixedSizeVectorDefault{Int}(reverse!(bounces)),
            FixedSizeVectorDefault{Int}(passes), power, delay.phase_m, delay.group_m))
        steps[end] = _GhostStep(index, order + 1, order + 1, 0, length(ledger))
    end
    permutation = sortperm(ledger; by=path -> path.bounces)
    destinations = invperm(permutation)
    schedule = steps[keep]
    for (k, step) in enumerate(schedule)
        step.output == 0 && continue
        schedule[k] = _GhostStep(step.action, step.source, step.target, 0, destinations[step.output])
    end
    search = (; max_bounces, min_power, max_visits, max_paths, examined, pruned, order_stops,
        propagations=count(step -> step.gap != 0 && !iszero(gaps[step.gap].thickness_m), schedule))
    return ledger[permutation], schedule, search
end

# Re-evaluate all input Fourier modes on a finer centered grid over the same
# physical period. Each axis carries sqrt(n/m) to preserve the sum of |E|².
function _ghost_interpolation(::Type{T}, meta, m) where {T}
    n = meta.dimensions[1]
    n == m && return nothing
    center = _twice_axis_center(n, meta.centering[1]) / 2
    kernel = Matrix{Complex{T}}(undef, m, n)
    for j in 1:n, i in 1:m
        x = (i - (m + 1) / 2) / m - (j - 1 - center) / n
        # Sum the geometric progression from -floor(n/2) to ceil(n/2)-1.
        phase = iseven(n) ? cispi(-x) : 1.0 + 0.0im
        kernel[i, j] = sqrt(n / m) * phase * sinc(n * x) / sinc(x)
    end
    return kernel
end

"""
    prepare_ghost_paths(input, faces, gaps; max_bounces=2, min_power=0,
        max_visits=100000, max_paths=4096, output_size=size(input.values, 1),
        fft_threads=nothing)

Prepare scalar transmission through ordered `OpticalInterface` surfaces with
one `OpticalLayer` between each pair and unit exterior indices. Add ideal end
planes for entrance and exit propagation. Supply a square metric host
`ElectricField` with ComplexF32 or ComplexF64 samples. The same-size output
keeps the input grid. Larger sizes interpolate onto a centered grid over the
same physical period with cell-integrated power normalization.

Omit `fft_threads` to inherit the current FFT planner setting. With non-Apple
native FFTW, supply a positive thread count to bind only these plans. Combine
with `Backends.with_measured_ffts` for repeated execution. The caller selects
the FFTW worker policy separately before preparing any models.

The direct beam always survives. Internal paths have even order up to
`max_bounces` and a positive power bound of at least `min_power`. Hard limits
on attempted visits and completed paths raise errors. `plan.search` reports
attempted visits, power-pruned branches, order stops and retained propagations.
`plan.ledger` uses one-based surface numbers in lexicographic bounce order.
"""
function prepare_ghost_paths(input::ElectricField, faces, gaps;
        max_bounces::Int=2, min_power::Real=0, max_visits::Int=100_000,
        max_paths::Int=4096, output_size::Int=size(input.values, 1),
        fft_threads::Union{Nothing,Int}=nothing)
    meta = input.metadata
    _require_propagation_grid(meta, "ghost paths")
    _require_cartesian_axes(meta)
    T = real(eltype(input.values))
    T in (Float32, Float64) && typeof(input.values) === Matrix{Complex{T}} ||
        throw(ArgumentError("expected a ComplexF32 or ComplexF64 host matrix"))
    n = size(input.values, 1)
    output_size >= n || throw(ArgumentError("output must retain all input frequencies"))
    length(faces) == length(gaps) + 1 || throw(DimensionMismatch("one gap per adjacent pair"))
    max_bounces >= 0 && iseven(max_bounces) || throw(ArgumentError("expected even bounce limit"))
    0 <= min_power <= 1 || throw(ArgumentError("power threshold must lie in [0,1]"))
    λ = Float64(electric_field_wavelength(meta.spectral))
    indices = Float64[1.0]
    for gap in gaps
        push!(indices, material_indices(gap.medium, λ).phase)
    end
    push!(indices, 1.0)
    actions = _GhostAction{T}[]
    screens = Union{Nothing,Matrix{T}}[]
    phasors = Union{Nothing,Matrix{Complex{T}}}[]
    for (i, face) in enumerate(faces)
        _ghost_map(face.aperture, meta.dimensions)
        _ghost_map(face.pattern, meta.dimensions)
        screen = face.opd_m
        if !isnothing(screen)
            typeof(screen) === Matrix{T} && size(screen) == meta.dimensions ||
                throw(ArgumentError("live OPD must match the input grid and real precision"))
        end
        push!(screens, screen)
        push!(phasors, isnothing(screen) ? nothing : similar(input.values))
        for backward in (false, true), reflection in (false, true)
            push!(actions, _ghost_action(T, meta, λ, face, i, indices[i], indices[i + 1],
                backward, reflection))
        end
    end
    ledger, schedule, search = _ghost_search(actions, gaps, λ, max_bounces,
        Float64(min_power), max_visits, max_paths)
    carriers = Complex{T}[_cube_phasor(path.phase_m, λ) for path in ledger]
    transfers = Matrix{Complex{T}}[]
    for (i, gap) in enumerate(gaps)
        distance = gap.thickness_m / indices[i + 1]
        transfer = iszero(distance) ? Matrix{Complex{T}}(undef, 0, 0) :
            last(_prepare_fresnel_transfer(meta, distance))
        push!(transfers, transfer)
    end
    m = output_size
    interpolation = _ghost_interpolation(T, meta, m)
    plan = _GhostPlan{T,typeof(search)}(λ, Float64(meta.sampling[1]) * (n / m),
        FixedSizeVectorDefault{_GhostPath}(ledger), search, FixedSizeVectorDefault{_GhostStep}(schedule),
        FixedSizeVectorDefault{_GhostAction{T}}(actions), FixedSizeVectorDefault{Matrix{Complex{T}}}(transfers),
        FixedSizeVectorDefault{Complex{T}}(carriers), interpolation)
    slots = [similar(input.values) for _ in 1:maximum(step -> step.target, schedule)]
    fft = _with_fft_threads(fft_threads) do
        _native_fresnel_fft(first(slots))
    end
    intermediate = isnothing(interpolation) ? nothing : Matrix{Complex{T}}(undef, m, n)
    workspace = _GhostWorkspace{T,typeof(fft)}(fft, FixedSizeVectorDefault{eltype(slots)}(slots),
        FixedSizeVectorDefault{eltype(phasors)}(phasors), intermediate, zeros(Complex{T}, m, m))
    envelopes = [zeros(Complex{T}, m, m) for _ in ledger]
    return PreparedGhostPaths(plan, input.values, FixedSizeVectorDefault{eltype(screens)}(screens),
        workspace, FixedSizeVectorDefault{eltype(envelopes)}(envelopes), zeros(T, m, m))
end

function _ghost_visit!(target, source, action, phasor)
    if isnothing(action.map) && isone(action.weight)
        if isnothing(phasor)
            target === source || copyto!(target, source)
        else
            @. target = source * phasor
        end
    else
        weight = isnothing(action.map) ? action.weight : action.map
        if isnothing(phasor)
            @. target = source * weight
        else
            @. target = (source * weight) * phasor
        end
    end
    return target
end

"""
    propagate_ghost_paths!(prepared)

Read the bound field and live screens, overwrite all path envelopes, and
return the retained coherent intensity image. Inputs remain unchanged.
"""
function propagate_ghost_paths!(prepared::PreparedGhostPaths)
    return _propagate_ghost_paths!(prepared, nothing)
end

function _propagate_ghost_paths!(prepared, checkpoints)
    (; plan, input, screens, workspace, envelopes, image) = prepared
    total = _ghost_coherent!(plan, input, screens, workspace, envelopes, checkpoints)
    @. image = abs2(total)
    return image
end

_ghost_envelope(envelopes, i) = envelopes[i]
_ghost_envelope(scratch::Matrix, i) = scratch

function _ghost_coherent!(plan, input, screens, workspace, envelopes, checkpoints)
    (; slots, phasors, total, fft) = workspace
    for i in eachindex(screens)
        screen = screens[i]
        isnothing(screen) && continue
        phasor = phasors[i]
        for k in eachindex(screen)
            phasor[k] = _cube_phasor(screen[k], plan.wavelength_m)
        end
    end
    copyto!(first(slots), input)
    fill!(total, 0)
    for (i, step) in enumerate(plan.steps)
        checkpoint = isnothing(checkpoints) ? nothing : checkpoints[i]
        if !isnothing(checkpoint) && !isnothing(checkpoint.source)
            copyto!(checkpoint.source, slots[step.source])
        end
        action = plan.actions[step.action]
        field = _ghost_visit!(slots[step.target], slots[step.source], action, phasors[action.face])
        if step.gap != 0
            transfer = plan.transfers[step.gap]
            if !isnothing(checkpoint) && !isnothing(checkpoint.spectrum)
                if isempty(transfer)
                    # A zero gap is exactly the identity, even while recording
                    # its nonzero thickness derivative.
                    copyto!(checkpoint.spectrum, field)
                    enqueue_fft_plan!(checkpoint.spectrum, fft.forward)
                else
                    enqueue_fft_plan!(field, fft.forward)
                    field .*= transfer
                    copyto!(checkpoint.spectrum, field)
                    enqueue_fft_plan!(field, fft.inverse)
                end
            else
                isempty(transfer) || _enqueue_fresnel!(field, transfer, fft)
            end
        else
            if !isnothing(checkpoint) && !isnothing(checkpoint.exit)
                copyto!(checkpoint.exit, field)
            end
            out = _ghost_envelope(envelopes, step.output)
            kernel = plan.interpolation
            if isnothing(kernel)
                copyto!(out, field)
            else
                mul!(workspace.intermediate, kernel, field)
                mul!(out, workspace.intermediate, transpose(kernel))
            end
            carrier = plan.carriers[step.output]
            @. total += carrier * out
        end
    end
    return total
end

"""
    ghost_path_metrics!(model::PreparedGhostPaths)

Refresh the bound fields and image and return a standalone, monochromatic
snapshot. `direct_power` is summed squared amplitude on the output grid.
Each `paths` row identifies a secondary by its ledger `index`, with excess
bulk `phase_m` and `group_m`. Relative to direct power, `relative_power`
is the isolated path power, `direct_interference` is its signed cross term
with the direct field and `max_direct_interference` is the largest possible
magnitude of that term under a uniform phase change.

`fractional_change` includes interference among all retained paths. All
ratios use the same positive finite direct power. This diagnostic allocates
the report and accumulates in double precision.
"""
function ghost_path_metrics!(model::PreparedGhostPaths)
    propagate_ghost_paths!(model)
    (; plan, envelopes) = model
    direct = first(envelopes)
    direct_power = sum(z -> abs2(ComplexF64(z)), direct)
    isfinite(direct_power) && direct_power > 0 ||
        throw(ArgumentError("expected positive finite direct power"))

    paths = map(2:length(envelopes)) do index
        path = plan.ledger[index]
        envelope = envelopes[index]
        power = 0.0
        overlap = 0.0 + 0.0im
        for j in eachindex(direct, envelope)
            value = ComplexF64(envelope[j])
            power += abs2(value)
            overlap += conj(ComplexF64(direct[j])) * value
        end
        cross = 2 * plan.carriers[index] * overlap / direct_power
        return (; index, path.phase_m, path.group_m, relative_power=power / direct_power,
            direct_interference=real(cross), max_direct_interference=abs(cross))
    end

    # Sum the secondaries separately so faint returns survive subtraction
    # of the much brighter direct beam, including for single precision.
    change = 0.0
    for j in eachindex(direct)
        secondary = 0.0 + 0.0im
        for k in 2:length(envelopes)
            secondary += ComplexF64(plan.carriers[k]) * ComplexF64(envelopes[k][j])
        end
        change += abs2(secondary) + 2 * real(conj(ComplexF64(direct[j])) * secondary)
    end
    return (; direct_power, paths, fractional_change=change / direct_power)
end
