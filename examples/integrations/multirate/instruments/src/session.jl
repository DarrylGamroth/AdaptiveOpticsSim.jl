# The session owns one complete snapshot and never returns it to the caller.
const History = Vector{@NamedTuple{raw::Matrix{UInt16}, command::Vector{Float32},
    feedback::Vector{Float32}, pupil::Matrix{Float32}}}

struct Reference
    history::History
    bytes::Int
end

function retain(history::History, limit)
    iszero(limit) && return nothing
    bytes = Base.summarysize(history)
    return bytes <= limit ? Reference(history, bytes) : nothing
end

mutable struct ReplaySession
    const limit::Int
    identity::String
    reference::Union{Nothing,Reference}

    function ReplaySession(limit::Int)
        limit >= 0 || throw(ArgumentError("negative retained history limit"))
        return new(limit, "", nothing)
    end
end

function Base.close(session::ReplaySession)
    session.reference = nothing
    session.identity = ""
    return nothing
end

retained_bytes(s::ReplaySession) = isnothing(s.reference) ? 0 : s.reference.bytes

# Compare dense, finite CPU products exactly, including the sign of zero.
same_product(a, b) = typeof(a) === typeof(b) && size(a) == size(b) &&
    reinterpret(UInt8, vec(a)) == reinterpret(UInt8, vec(b))

function compare_bytes(history, expected, n)
    @assert length(history) == length(expected) == n
    for (i, (frame, truth)) in enumerate(zip(history, expected))
        @assert keys(frame) == keys(truth) == PRODUCT_NAMES
        changed = filter(k -> !same_product(frame[k], truth[k]), PRODUCT_NAMES)
        isempty(changed) || return (i, join(changed, '+'))
    end
    return (0, "")
end

# A callback can still fail after comparison, e.g. at the graph storage check.
# Keep a candidate private to this invocation until the entire replay returns.
mutable struct Verification
    const hashes::Array{UInt8,3}
    const reference::Union{Nothing,Reference}
    const limit::Int
    pending::Union{Nothing,Reference}
end

function compare_history(history, check::Verification, n)
    if !isnothing(check.reference)
        return compare_bytes(history, check.reference.history, n)
    end
    result = compare_history(history, check.hashes, n)
    if iszero(first(result))
        check.pending = retain(history, check.limit)
    end
    return result
end

function verify_replay!(run!, session, baseline, plans, direct)
    # A different horizon can rewrite optimized wisdom under the same CPU
    # decision generation. Include the actual restored bytes in this key.
    identity = baseline.identity * plans.snapshot
    session.identity == identity || close(session)
    reference = isnothing(direct) ? session.reference : direct
    check = Verification(baseline.hashes, reference, session.limit, nothing)
    result, attempts = run!(check)
    replaced = !isnothing(session.reference) && plans.snapshot != result.snapshot
    if !replaced && length(attempts) == 1 && iszero(only(attempts).mismatch)
        session.reference = isnothing(reference) ? check.pending : reference
        session.identity = baseline.identity * result.snapshot
    else
        # A rejected optimized attempt and its diagnostic retry are ineligible.
        close(session)
    end
    return (; result, attempts, verifier=isnothing(reference) ? :sha256 : :bytes)
end

function prepare_reference(session, spec, digest, directory, n)
    direct = Ref{Union{Nothing,Reference}}(nothing)
    baseline = cached_reference(directory, reference_key(digest, n), n) do
        close(session)
        history = reference(spec, n)
        direct[] = retain(history, session.limit)
        return history
    end
    cache = mkpath(joinpath(directory, "staged", "0"); mode=0o700)
    plans = optimized_plans!(cache, baseline)
    return (; baseline, cache, plans, direct=direct[])
end

function diagnostics(n; trace=false)
    return (; attempts=Attempt[], stamps=ntuple(_ -> zeros(UInt64, n + 1), 2),
        diagnostics=AlgorithmGraphs.GraphCPUDiagnostics(), trace_frames=trace ? n : 0,
        traces=TraceSummary[])
end

"""
    replay!(session, root, name, directory; expected_frames=2000)

Verify a fresh 200-exposure loop. Use an exclusive CPU process with native
FFTW, one initial FFTW and BLAS thread and a trusted single-writer directory.
A zero-byte session uses fingerprints throughout. Only timing, selection and
validation metadata leave the session. Close it to release retained storage.
"""
function replay!(session::ReplaySession, root, name, directory;
        expected_frames=EXPECTED_FRAMES, n=FRAMES, candidates=CANDIDATES, max_cores=4)
    return replay!(session, diagnostics(n), root, name, directory;
        expected_frames, n, candidates, max_cores)
end

function replay!(session::ReplaySession, log, root, name, directory;
        expected_frames=EXPECTED_FRAMES, n=FRAMES, candidates=CANDIDATES, max_cores=4)
    try
        isempty(log.attempts) || throw(ArgumentError("use a fresh attempt log"))
        @assert FFTW.get_num_threads() == BLAS.get_num_threads() == 1
        digest = last(only(filter(c -> first(c) == name, CASES)))
        spec = inputs_for(abspath(root, name), digest)
        timing = @timed prepare_reference(session, spec, digest, directory, n)
        (; baseline, cache, plans, direct) = timing.value
        verified = verify_replay!(session, baseline, plans, direct) do expected
            data = (; spec, history=nothing, expected, n, log..., expected_frames)
            result = staged!(data, directory, cache, baseline, plans; candidates, max_cores)
            return result, data.attempts
        end
        serial_frames = n * (!baseline.hit + (length(verified.attempts) > 1))
        return (; verified..., log.stamps, baseline.digest, serial_frames,
            retained=retained_bytes(session), reference_ms=1e3 * timing.time,
            reference_bytes=timing.bytes, reference_compile_ms=1e3 * timing.compile_time)
    catch
        close(session)
        rethrow()
    end
end
