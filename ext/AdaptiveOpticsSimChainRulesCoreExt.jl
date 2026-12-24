module AdaptiveOpticsSimChainRulesCoreExt

import AdaptiveOpticsSim.Optics
import ChainRulesCore as CRC

# The prepared response is a fixed operator. Rebuilding its prescription is
# outside this rule, which differentiates only the real mode coefficients.
function CRC.rrule(::typeof(*), J::Optics.GhostResponse{T},
        x::AbstractVector{T}) where {T<:Union{Float32,Float64}}
    output = J * x
    project_seed = CRC.ProjectTo(output)
    project = CRC.ProjectTo(x)
    function response_pullback(cotangent)
        seed = CRC.unthunk(cotangent)
        dx = seed isa CRC.AbstractZero ? CRC.ZeroTangent() : project(J' * project_seed(seed))
        return CRC.NoTangent(), CRC.NoTangent(), dx
    end
    return output, response_pullback
end

_screen_tangent(::Nothing) = CRC.NoTangent()
_screen_tangent(gradient) = gradient

function CRC.rrule(::typeof(Optics.ghost_field), model::Optics.PreparedGhostPaths{T},
        input::Matrix{Complex{T}}, screens::S) where {T,S<:Tuple}
    output, record = Optics._ghost_field_record(model, input, screens)
    count = Val(length(screens))
    function field_pullback(cotangent)
        seed = CRC.unthunk(cotangent)
        if seed isa CRC.AbstractZero
            return CRC.NoTangent(), CRC.NoTangent(), CRC.ZeroTangent(), CRC.ZeroTangent()
        end
        dx, gradients = Optics._ghost_field_pullback(record, seed, T, count)
        ds = CRC.Tangent{S}(map(_screen_tangent, gradients)...)
        return CRC.NoTangent(), CRC.NoTangent(), dx, ds
    end
    return output, field_pullback
end

end
