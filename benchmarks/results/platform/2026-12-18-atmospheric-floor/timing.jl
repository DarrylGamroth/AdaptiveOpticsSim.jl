# Integer counts on the GPI2 clock. Zero delays request matched-state
# simulation controls. A sequential sign has to finish its entire chop.
const EXPOSURES = (1, 2, 4, 5, 10, 20)
const SEPARATIONS = (1, 2, 4, 5, 8, 10, 20, 30, 40, 60)

function timing_grid(branch, probed)
    rows = NamedTuple[]
    for e in EXPOSURES
        chops = branch == :low ? (0,) : (0, EXPOSURES...)
        for h in chops, d in (probed ? (0, SEPARATIONS...) : (0,))
            0 < h < e && continue
            0 < d < h + e && continue
            span = e + h + d
            span <= SLOT || continue
            control = (branch == :scc && h == 0) || (probed && d == 0)
            start = 1 + (SLOT - span) ÷ 2
            push!(rows, (; e, h, d, control, sampling=:single, start, stride=span, count=1))
            # Continuous cadence. Keep the phase interval fixed across
            # sign changes. Each 40 ms slot must contain whole repeats.
            control && continue
            if branch == :scc && probed && d != 2h
                continue
            end
            spacing = branch == :scc ? h : probed ? d : e
            stride = spacing * (branch == :scc ? 2 : 1) * (probed ? 2 : 1)
            SLOT % stride == 0 || continue
            start = 1 + (spacing - e) ÷ 2
            push!(rows, (; e, h, d, control, sampling=:continuous, start, stride,
                count=SLOT ÷ stride))
        end
    end
    return rows
end

# Sum projected samples in the actual exposure windows. The signs of
# the differences follow the optical state even when its time is reversed.
function timed_estimate(slots, branch, probed, row, reverse_sign, reverse_chop)
    (; e, h, d, start, stride, count) = row
    x = zeros(4)
    arms = branch == :low ? (:low,) : (:f, :u)
    sides = probed ? (:plus, :minus) : (:zero,)
    for slot in slots, arm in arms, side in sides
        later_arm = branch == :scc && xor(arm == :u, reverse_chop)
        later_sign = probed && xor(side == :minus, reverse_sign)
        first_sample = start + h * later_arm + d * later_sign
        sign = (arm == :u ? -1 : 1) * (side == :minus ? -1 : 1)
        y = slot[arm][side].coefficients
        for k in 0:count-1
            t = first_sample + k * stride
            for j in t:t+e-1, i in eachindex(x)
                x[i] += sign * y[i, j]
            end
        end
    end
    # Each probe block already contains its share of the joint inverse.
    # The unprobed calibration instead gives one estimate per slot.
    return x ./ (e * count * (probed ? 2PROBE_NM : length(slots)))
end

# Even/odd components of the two timing switches. Their squared norms
# sum to the average squared error across the four possible read orders.
function components(a, b, c, d)
    return (; matched=((a+b)+(c+d))/4, probe=((a-b)+(c-d))/4,
        chop=((a+b)-(c+d))/4, interaction=((a-b)-(c-d))/4)
end

function timing_errors(slots, branch, probed, row)
    at(s, h) = timed_estimate(slots, branch, probed, row, s, h)
    a, b, c, d = at(false, false), at(true, false), at(false, true), at(true, true)
    return (; forward=a, parts=components(a, b, c, d))
end
