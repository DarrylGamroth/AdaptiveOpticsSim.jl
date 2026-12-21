# Convert the two signed responses into odd and even components.
# Both arguments must already have had the zero-command flat removed.
function parity_terms(plus, minus, scale)
    odd = (plus - minus) / 2
    even = (plus + minus) / 2
    return (; plus, minus, odd, even, slope=odd / scale)
end

function response_terms(values)
    # Preserve changes of sign until after the temporal average.
    full, half, coarse, fine = map(eachindex(SCALES)) do j
        parity_terms(values[1, j], values[2, j], SCALES[j])
    end
    # The short secant is a local slope estimate. Halving its step
    # measures sensitivity to truncation and to numerical cancellation.
    linear = fine.slope
    step_change = fine.slope - coarse.slope
    slope_change = full.slope - half.slope
    curvature_change = full.even - 4 * half.even
    return (; full, half, linear, step_change, slope_change, curvature_change)
end

function partition_response(pair, scale, linear)
    local_term = scale * linear
    odd_excess = pair.odd - local_term
    nonlinear = odd_excess + pair.even
    return (; pair.plus, pair.minus, pair.odd, pair.even, local_term, odd_excess, nonlinear)
end

# Widen before chopping or subtracting the flat. Project all signed
# images together using the same fixed inverse for both polarities.
function project_pairs(device, K, flat, shots, branch)
    zero = camera_signal(flat, branch)
    function column(pair, sign)
        return pixels(camera_signal(pair[sign], branch) - zero)
    end
    images = stack(column(pair, sign) for sign in (:plus, :minus), pair in shots)
    x, err = estimates(device, K, reshape(images, size(images, 1), :))
    @assert err < 1e-9
    return (; values=reshape(x, size(K, 2), 2, length(SCALES)), err)
end

function signed_replay(device, label, scratch, folder)
    fit = wait_for(joinpath(scratch, "fit-amd.bin"))
    flat = wait_for(joinpath(scratch, "flat-cu.bin"))
    open(joinpath(folder, "signed-$label.csv"), "w") do io
        println(io, "seed,rotation,stratum,branch,mode,scale,plus_nm,minus_nm,relative_projection")
        for seed in FLOOR_SEEDS, r in 1:ROTATIONS, k in 1:STRATA
            data = wait_for(shot_path(scratch, "cu", seed, r, k))
            for b in BRANCHES
                x = project_pairs(device, fit[b].K, flat, data.shots, b)
                for (j, mode) in pairs(probe_ids), (i, a) in pairs(SCALES)
                    row = (seed, r, k, b, mode, a, x.values[j, 1, i], x.values[j, 2, i], x.err)
                    println(io, join(row, ','))
                end
            end
        end
    end
end
