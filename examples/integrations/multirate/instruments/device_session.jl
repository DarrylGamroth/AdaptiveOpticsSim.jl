# The submitting task owns one captured plant and one controller. A failed
# run retires the session instead of returning partial output to its owner.
mutable struct DeviceSession{L}
    loop::Union{Nothing,L}
    const task::Task
    busy::Bool
end

DeviceSession(loop::L) where {L} = DeviceSession{L}(loop, current_task(), false)

function require_idle(session)
    current_task() === session.task || error("device session belongs to another task")
    session.busy && error("device session is executing")
end

function Base.close(session::DeviceSession)
    require_idle(session)
    session.loop = nothing
    return nothing
end

function with_device_loop!(run!, session::DeviceSession)
    require_idle(session)
    loop = session.loop
    isnothing(loop) && error("closed device session")
    session.busy = true
    try
        result = run!(loop)
        session.loop = result.loop
        return result
    catch
        session.loop = nothing
        rethrow()
    finally
        session.busy = false
    end
end

# A campaign owns a fixed number of complete resets. The application can
# submit another campaign to the same session until it closes or fails.
function replay_campaign!(measure!, session::DeviceSession, reference, loops)
    loops > 0 || throw(ArgumentError("expected a positive replay count"))
    for trial in 1:loops
        with_device_loop!(session) do loop
            result = measure!(loop, trial)
            result.valid && result.digest == reference.digest ||
                error("reset failed history verification")
            return result
        end
    end
    return nothing
end
