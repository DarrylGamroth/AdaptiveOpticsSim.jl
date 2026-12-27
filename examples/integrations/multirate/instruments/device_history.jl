# A reference belongs to one instrument in one invocation. Only the package
# driver can opt into the same bounded, private verifier as CPU replay.
if get(ENV, "REVOLT_DEVICE_APPLICATION", "script") == "package"
    import REVOLTReplay
end

function history_check(digest)
    limit = parse(Int, get(ENV, "REVOLT_DEVICE_REFERENCE_BYTES", "0"))
    limit >= 0 || throw(ArgumentError("negative history budget"))
    if iszero(limit)
        return (; digest, session=nothing)
    end
    get(ENV, "REVOLT_DEVICE_APPLICATION", "script") == "package" ||
        error("retained histories require the REVOLTReplay application")
    return (; digest, session=REVOLTReplay.ReplaySession(limit))
end

function verify_history!(check, history)
    (; digest, session) = check
    if !isnothing(session) && !isnothing(session.reference)
        reference = session.reference
        mismatch, _ = REVOLTReplay.compare_bytes(history, reference.history, FRAMES)
        # Record an actual hash for any rejected trial.
        actual = iszero(mismatch) ? digest : history_digest(history)
        iszero(mismatch) || actual != digest || error("history shape or element type changed")
        return (; actual, verifier=:bytes, retained=reference.bytes)
    end
    actual = history_digest(history)
    if !isnothing(session) && actual == digest
        # Reset overwrites every product in the measured loop.
        session.reference = deepcopy(REVOLTReplay.retain(history, session.limit))
    end
    retained = isnothing(session) ? 0 : REVOLTReplay.retained_bytes(session)
    return (; actual, verifier=:sha256, retained)
end
