include("budget.jl")
using AdaptiveOpticsSim, AdaptiveOpticsSim.Optics, Random, SparseArrays
import AdaptiveOpticsCalibration as C
const R = C.Reconstructors
const Cal = AdaptiveOpticsSim.Calibration
const PB = C.ProbeBases
@test budget == 1

function mirror(T, side, pixels; shift=0, width=1, kw...)
    tel = Telescope(; resolution=pixels, diameter=8, T)
    return DeformableMirror(tel; n_act=side, influence_width=width / side, T,
        misregistration=Misregistration(; shift_x=shift, T), kw...)
end

# Sample the implemented surface independently of the fitted operator.
function columns(dm)
    s = dm.state
    return reduce(hcat, map(eachindex(s.coefs)) do j
        fill!(s.coefs, 0)
        s.coefs[j] = 1
        update_surface!(dm)
        copy(vec(s.opd))
    end)
end

function profile(action!, y, x)
    action!(y, x)
    bytes = @allocated action!(y, x)
    samples = [1e6 * (@elapsed action!(y, x)) for _ in 1:31]
    return (bytes, minimum(samples), median(samples), maximum(samples))
end
