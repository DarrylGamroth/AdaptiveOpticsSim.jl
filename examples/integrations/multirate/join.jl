# Only the submitting task can retire this ticket. The callback owns disjoint
# outputs, reads completed inputs, and returns with its own work joined.
# If both branches throw, the wait error takes precedence. Its stream must
# be recovered before storage can be reused. Both graphs keep their own flags.
function with_pending_step!(independent!::F, graph) where {F}
    ticket = step_graph_async!(graph)
    try
        independent!()
    finally
        wait_graph_step!(ticket)
    end
    return nothing
end
