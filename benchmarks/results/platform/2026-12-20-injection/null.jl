# A correction can redistribute light even in the absence of any
# injected signal. Measure that effect separately on the same pupils.
function null_control(folder, cams, phot, fit, ref, fields, flat, skies, support)
    open(joinpath(folder, "null.csv"), "w") do io
        println(io, "seed,mode1_nm,mode2_nm,mode29_nm,mode30_nm,offset_rms_nm," *
            "inner,outer,uncorrected,corrected,peak_ratio,flux_ratio")
        for (seed, pupil) in zip(STATES, (flat, skies...))
            estimate = recover(fit, sense(cams, pupil), ref)
            offset = reshape(fields * estimate, size(pupil))
            rms = 1e9 * std(offset[support]; corrected=false)
            before = image_at(cams.science, pupil)
            after = image_at(cams.science, pupil - offset)
            for (band, ids) in zip(BANDS, phot.bins)
                row = (seed, estimate..., rms, first(band), last(band)+1,
                    mean(view(before, ids))/phot.peak, mean(view(after, ids))/phot.peak,
                    maximum(after)/maximum(before), sum(after)/sum(before))
                println(io, join(row, ','))
            end
        end
    end
end
