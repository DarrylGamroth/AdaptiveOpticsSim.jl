module QualifiedGraphWarmup

using ExportedGraphWarmup, Serialization

const compiled = Base.generating_output()

if compiled
    # Loading the host workload first establishes the same extension methods
    # as the process that observed the concrete graph.
    for signature in deserialize(ENV["AOS_QUALIFICATION_SIGNATURES"])
        precompile(signature) || error("could not precompile $(first(signature.parameters))")
    end
end

end
