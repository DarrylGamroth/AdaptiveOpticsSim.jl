"""
    WavefrontSensors.with_pyramid_tuning(f; max_workers=Threads.nthreads(:default),
        scratch_bytes=256 * 1024^2, cache_dir=nothing)

Time serial and feasible parallel CPU modulation counts for each Pyramid rate
stage prepared by `f`. The limits and fallbacks are those of [`with_pyramid_workers`](@ref).
Trials use a synthetic pupil and private outputs. No graph, detector or source
state advances. Only the selected workers remain bound to the live stage.
Pass a trusted local `cache_dir` to reuse the selected count across preparations.
A hit skips timing and checks a parallel team against serial native intensity
with the new FFT plans. Delete the directory entries to retune after load changes.
Without a directory each invocation repeats the search.
"""
function with_pyramid_tuning(f::F; max_workers::Int=Threads.nthreads(:default),
        scratch_bytes::Int=256 * 1024^2,
        cache_dir::Union{Nothing,AbstractString}=nothing) where {F}
    !isnothing(cache_dir) && isempty(strip(cache_dir)) &&
        throw(ArgumentError("Pyramid cache directory must be nonempty"))
    directory = isnothing(cache_dir) ? nothing : abspath(cache_dir)
    return _with_pyramid_workers(f, max_workers, scratch_bytes, true, directory)
end

# Input bindings can be uninitialized at graph preparation. Use the declared
# shape and precision only, with asymmetric structure to exercise the mask.
function _pyramid_probe(input::PupilFunction{M,S,A,O,B}) where {M,S,A,O,B}
    T = eltype(input.opd)
    n = size(input.opd, 1)
    amplitude = ones(T, n, n)
    opd = T[1e-7 * sinpi((3i + 5j) / n) for i in 1:n, j in 1:n]
    return PupilFunction{M,S,Matrix{T},Matrix{T},B}(input.metadata, input.support,
        amplitude, opd, input.aperture_revision)
end

function _pyramid_probe(input::ElectricField)
    T = eltype(input.values)
    n = size(input.values, 1)
    values = T[cispi((3i + 5j) / n) for i in 1:n, j in 1:n]
    return ElectricField(input.metadata, values)
end

# Trial teams borrow prefixes of a single set of helper arrays and FFT plans.
# Their tasks bind only the probe and may be collected after selection.
function _pyramid_trial!(output, front_end, probe, team, count, factor)
    workers = count == 1 ? nothing :
        (; team.points, helpers=view(team.helpers, 1:(count - 1)))
    start = time_ns()
    native = _prepared_pyramid_rate!(workers, front_end, probe, launch_kernel!, execute_fft_plan!)
    bin2d!(output, native, factor)
    return time_ns() - start
end

function _valid_pyramid_team(front_end, input, buffers, points)
    probe = _pyramid_probe(input)
    native = _pyramid_native_rate!(front_end, probe, launch_kernel!, execute_fft_plan!)
    all(isfinite, native) && maximum(native) > 0 || return false
    reference = copy(native)
    fill!(native, NaN)
    team = _pyramid_team(front_end, probe, buffers, points)
    _prepared_pyramid_rate!(team, front_end, probe, launch_kernel!, execute_fft_plan!)
    return native == reference
end

function _tune_pyramid_workers(front_end, input, buffers, points, bytes, path)
    probe = _pyramid_probe(input)
    team = _pyramid_team(front_end, probe, buffers, points)
    n = input.metadata.dimensions[1]
    factor = pyramid_output_sampling_factor(front_end, n)
    output = similar(first(buffers).intensity, pyramid_output_dimensions(front_end, n))
    trial!(count) = _pyramid_trial!(output, front_end, probe, team, count, factor)
    trial!(1)
    # Check the unbinned plane consumed by any subsequent LGS elongation.
    # Equal bin sums alone can hide different native spatial distributions.
    native = pyramid_propagation_workspace(front_end).intensity
    reference = copy(native)
    # A dark or nonfinite probe cannot qualify a new execution strategy.
    all(isfinite, reference) && maximum(reference) > 0 || return 1
    limit = length(buffers) + 1
    valid = trues(limit)
    for count in 2:limit
        fill!(native, NaN)
        trial!(count)
        valid[count] = native == reference
    end
    # Rotate the first candidate and exclude warmup and validation from timings.
    times = fill(Inf, 3, limit)
    for round in axes(times, 1), i in 1:limit
        count = mod1(i + round - 1, limit)
        valid[count] || continue
        times[round, count] = trial!(count) * 1e-6
        valid[count] = native == reference
    end
    medians = [valid[i] ? median(view(times, :, i)) : Inf for i in 1:limit]
    selected = argmin(medians)
    _save_pyramid_count(path, selected)
    @info "CPU Pyramid modulation" pupil=n points selected extra_bytes=(selected - 1) * bytes median_ms=medians cache_hit=false
    return selected
end
