function record(folder, cams, phot, fit, ref, fields, flat, skies)
    open(joinpath(folder, "calibration.csv"), "w") do io
        println(io, "pixels_per_lambda_d,clear_peak,core_fraction,condition_low,condition_scc")
        println(io, join((phot.scale, phot.peak, phot.core, fit.low.κ, fit.high.κ), ','))
    end
    open(joinpath(folder, "signed.csv"), "w") do io
        println(io, "seed,mode,nm,inner,outer,null_nm,absolute_nm,paired_nm," *
            "error_norm_nm,paired_error_norm_nm,crosstalk_nm,uncorrected," *
            "corrected,paired_corrected,perfect")
        for (seed, pupil) in zip(STATES, (flat, skies...))
            sweep!(io, cams, phot, fit, ref, fields, pupil, seed)
        end
    end
    @assert maximum(image_at(cams.clear, flat)) == phot.peak
    @assert sense(cams, flat) == ref
end
