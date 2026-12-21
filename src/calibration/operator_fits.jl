"""
    prepare_influence_correction(measure!, dm, commands; rtol, max_rank, local_correction=nothing)

Acquire opposite actuator columns once. The callback measure!(out, dm)
writes the full mirror OPD in metres in column-major order. The applied
actuator values must equal the prescribed signed perturbations. Mirror
buffers are restored on all exits. The returned plan borrows its geometry.
"""
function prepare_influence_correction(measure!, dm::DeformableMirror, commands::Union{AbstractMatrix,AdaptiveOpticsCalibration.ProbeBases.ProbeBlockPlan};
        rtol, max_rank, local_correction=nothing)
    state = dm.state
    prototype = commands isa AbstractMatrix ? commands : first(commands.data)
    compute_device(prototype) == compute_device(state.coefs) ||
        throw(InvalidConfiguration("probe device mismatch"))
    R = _AOC_RECONSTRUCTORS
    if !isnothing(local_correction)
        compute_device(local_correction) == compute_device(state.coefs) ||
            throw(InvalidConfiguration("local correction device mismatch"))
        any(a -> Base.mightalias(a, local_correction), (state.coefs, state.actuator_coefs, state.opd)) &&
            throw(InvalidConfiguration("local correction overlaps mirror state"))
    end
    method = R.StreamedCorrection(; rtol, max_rank)
    plan = AdaptiveOpticsCalibration.prepare(method, (state.modes, local_correction, commands))
    return _acquire_influence_correction!(measure!, dm, plan)
end

# The paired CPU replay also supplies a plan prepared from actuator panels.
# Keep one owner of physical staging, realization checks and restoration.
function _acquire_influence_correction!(measure!, dm, plan)
    state = dm.state
    saved = map(copy, (state.coefs, state.actuator_coefs, state.opd))
    function read_pair!(out, j, sign)
        if plan.commands isa AbstractMatrix
            state.coefs .= sign .* view(plan.commands, :, j)
        else
            AdaptiveOpticsCalibration.process!(state.coefs, plan.commands, sign == 1 ? 2j-1 : 2j)
        end
        update_surface!(dm)
        state.actuator_coefs == state.coefs ||
            throw(InvalidConfiguration("probe changed by actuator model"))
        measure!(out, dm)
        return out
    end
    try
        fit = AdaptiveOpticsCalibration.process(plan, read_pair!)
        return AdaptiveOpticsCalibration.prepare(_AOC_RECONSTRUCTORS.ResidualAction(), fit)
    finally
        copyto!(state.coefs, saved[1])
        copyto!(state.actuator_coefs, saved[2])
        copyto!(state.opd, saved[3])
    end
end

"""
    prepare_weighted_fit(dm, whitening, transform; rtol, max_iterations, damping=1,
                         representation=nothing)

Prepare an AOC weighted least-squares fit on the physical mirror influence
operator. Inputs are full pupil samples in metres. Provide whitening and
command factors on the mirror device. Use the returned commands with the
controller's chosen sign. By default use the native response. Pass
`representation=(choice, measurements)` to select a physical response
with `prepare_mirror_representation`. The solver owns its scratch.
"""
function prepare_weighted_fit(dm::DeformableMirror, whitening, transform;
        rtol, max_iterations, damping=1, representation=nothing)
    prototype = dm.state.coefs
    for factor in (whitening, transform)
        compute_device(factor) == compute_device(prototype) ||
            throw(InvalidConfiguration("weight device mismatch"))
    end
    method = _AOC_RECONSTRUCTORS.WeightedFit(; rtol, max_iterations, damping)
    response = isnothing(representation) ? dm.state.modes :
        prepare_mirror_representation(dm, representation...).product
    return AdaptiveOpticsCalibration.prepare(method,
        (response, whitening, transform, prototype))
end

"""
    prepare_mirror_representation(dm, choice, measurements; alternatives=(;))

Choose an influence representation using AOC RepresentationChoice and
measured costs keyed by compute_device(dm.state.coefs). The native map
is borrowed and the dense map is sampled on request. A :factored measurement
enables prepared Gaussian bases for separable grids. Unsupported grids
exclude this candidate from automatic selection. Explicit requests for an
unavailable representation fail. Custom builders take precedence for their
own names except :native and :dense.
All candidates must implement the same actuator-to-OPD response.
"""
function prepare_mirror_representation(dm::DeformableMirror, choice, measurements;
        alternatives=(;))
    isempty(intersect(keys(alternatives), (:native, :dense))) ||
        throw(InvalidConfiguration("reserved mirror representation"))
    device = compute_device(dm.state.coefs)
    state = dm.state
    if haskey(measurements, :factored) && !haskey(alternatives, :factored)
        if isnothing(state.separable_x) || isnothing(state.separable_y_t)
            measurements = Base.structdiff(measurements, (; factored=nothing))
        else
            alternatives = (; alternatives..., factored=() -> _factored_response(state))
        end
    end
    plan = AdaptiveOpticsCalibration.prepare(choice, (measurements, device))
    builders = (; native=() -> dm.state.modes,
        dense=() -> Optics.materialize_influence_matrix(dm), alternatives...)
    selected = AdaptiveOpticsCalibration.process(plan, builders)
    A = selected.product
    size(A) == size(dm.state.modes) && eltype(A) === eltype(dm.state.coefs) &&
        compute_device(similar(A, eltype(A), 0)) == device ||
        throw(InvalidConfiguration("incompatible mirror representation"))
    return selected
end

function _factored_response(state)
    weights = eltype(state.coefs).(vec(Optics._separable_surface_support(state.modes)))
    return _AOC_RECONSTRUCTORS.SeparableMap(state.separable_x, state.separable_y_t';
        weights)
end

"""
    estimate_registration(measure!, observed!, tel, dm, measurement, basis;
        misregistration_zero, epsilon, field_order, amplitude)

Estimate raw registration offsets with one response column per QR update.
observed!(out, j) supplies the raw response to amplitude * basis[:,j].
The reference and central differences use the same measurement convention.
Use deterministic optical callbacks. Returns ordered labels, units and
the AOC estimate, including rank and condition diagnostics on the host.
"""
function estimate_registration(measure!, observed!, tel::Telescope, dm::DeformableMirror,
        measurement::WFSMeasurement, basis::AbstractMatrix;
        misregistration_zero, epsilon, field_order, amplitude)
    T = eltype(dm.state.coefs)
    A = T(amplitude)
    isfinite(A) && !iszero(A) || throw(InvalidConfiguration("invalid calibration amplitude"))
    fields = Tuple(field_order)
    units = _misregistration_field_units(fields)
    model = influence_model(dm)
    supports_dm_misregistration_identification(model, topology(dm)) ||
        throw(UnsupportedAlgorithm("registration requires a grid-backed Gaussian mirror"))
    pupil = PupilFunction(tel; T)
    m = _interaction_measurement_length(measurement, pupil)
    domain = AdaptiveOpticsCalibration.Misregistration
    plan = AdaptiveOpticsCalibration.prepare(domain.StreamingRegistration(),
        (pupil.opd, m, size(basis, 2), fields, units))
    mirror(mis) = DeformableMirror(tel; topology=topology(dm), influence_model=model,
        misregistration=mis, T)
    reference = mirror(misregistration_zero)
    pairs = map(fields) do field
        step = T(misregistration_component(epsilon, field))
        base = T(misregistration_component(misregistration_zero, field))
        isfinite(step) && !iszero(step) && base + step != base - step ||
            throw(InvalidConfiguration("invalid registration step"))
        pos = mirror(update_misregistration(misregistration_zero, field, base + step))
        neg = mirror(update_misregistration(misregistration_zero, field, base - step))
        (pos, neg, step)
    end
    function response(mirror, j)
        return vec(interaction_matrix(measure!, mirror, measurement, pupil,
            view(basis, :, j:j); amplitude=A).matrix)
    end
    function read_block!(block, j)
        y = view(block, :, size(block, 2))
        observed!(y, j)
        y .-= response(reference, j)
        for (i, (pos, neg, step)) in enumerate(pairs)
            view(block, :, i) .= (response(pos, j) .- response(neg, j)) ./ (2 * step)
        end
        return block
    end
    estimate = AdaptiveOpticsCalibration.process(plan, read_block!)
    return (; estimate, field_order=fields, field_units=units)
end

"""
    prepare_spectral_gains(mask, modes, reference; block_size, cached=Int[], method)

Pass an aligned, dimensionless physical mode map or partial KL synthesis
and a complete reference frame to AOC. Mask, modes and frames share the
same even square sampling and device. Keep the borrowed modes fixed.
"""
function prepare_spectral_gains(mask, modes, reference; block_size, cached=Int[],
        method=AdaptiveOpticsCalibration.OpticalGains.GainSensing())
    C = AdaptiveOpticsCalibration
    sensing = C.OpticalGains.SpectralGainSensing(; block_size, cached, method)
    return C.prepare(sensing, (mask, modes, reference))
end
