const ERROR_GOAL = 0.005

function projected_tracks(scratch, label)
    return map(FLOOR_SEEDS) do seed
        batches = [wait_for(joinpath(scratch, "points-$label-$seed-$tile.bin"))
            for tile in 1:NTILES]
        maximum_error = maximum(x[a][s].err for x in batches, a in ARMS, s in SIDES)
        (; seed, batches, maximum_error)
    end
end

function score_floor(tracks, io, traces)
    header = "branch,estimator,sampling,control,exposure_ms,chop_lag_ms,sign_lag_ms,groups_per_slot"
    println(io, header, ",mode,total_nm,matched_nm,probe_nm,chop_nm,interaction_nm,forward_nm,min_sky_nm,max_sky_nm,passing_skies")
    println(traces, header, ",seed,rotation,mode,forward_nm,matched_nm,probe_nm,chop_nm,interaction_nm")
    for branch in (:low, :scc), probed in (false, true)
        mode = branch == :low ? 1 : 3
        for row in timing_grid(branch, probed)
            ids = (branch, probed ? :probe : :ordinary, row.sampling, row.control,
                row.e/2, row.h/2, row.d/2, row.count)
            by_seed = map(tracks) do track
                map(1:ROTATIONS) do rotation
                    slots = view(track.batches, 4rotation-3:4rotation)
                    result = timing_errors(slots, branch, probed, row)
                    for i in eachindex(probe_ids)
                        trace = (ids..., track.seed, rotation, probe_ids[i], result.forward[i],
                            (v[i] for v in result.parts)...)
                        println(traces, join(trace, ','))
                    end
                    parts = map(v -> abs2(v[mode]), result.parts)
                    (; total=sum(parts), parts..., forward=abs2(result.forward[mode]))
                end
            end
            rms = [sqrt(mean(x -> x.total, group)) for group in by_seed]
            observations = reduce(vcat, by_seed)
            errors = map(k -> sqrt(mean(x -> x[k], observations)), keys(first(observations)))
            @assert all(isfinite, errors)
            summary = (ids..., probe_ids[mode], errors..., extrema(rms)..., count(<=(ERROR_GOAL), rms))
            println(io, join(summary, ','))
        end
    end
end

function evaluate_floor(scratch, folder, label)
    tracks = projected_tracks(scratch, label)
    open(joinpath(folder, "floor-$label.csv"), "w") do io
        open(joinpath(label == "cpu" ? folder : scratch, "trace-$label.csv"), "w") do traces
            score_floor(tracks, io, traces)
        end
    end
end
