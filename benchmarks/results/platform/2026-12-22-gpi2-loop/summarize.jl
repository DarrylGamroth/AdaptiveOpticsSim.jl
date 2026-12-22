using YAML, Statistics

function summarize(directory)
    paths = sort(filter(p -> startswith(p, "validation-") && endswith(p, ".yaml"),
        readdir(directory)))
    isempty(paths) && error("No validation reports found")
    println("backend,side,training,case,incident_nm,residual_nm,ratio,median_step_ms")
    for path in paths
        report = YAML.load_file(joinpath(directory, path))
        @assert report["passed"]
        _, backend, side, training = split(first(splitext(path)), '-')
        for name in sort(collect(keys(report["cases"])))
            probe = report["cases"][name]
            before = probe["uncorrected_rms_m"]
            after = mean(probe["history_rms_m"][(end - 7):end])
            @assert after ≈ probe["residual_rms_m"] && after < 0.8 * before
            values = (1e9 * before, 1e9 * after, after / before, median(probe["step_ms"]))
            println(join((backend, side, training, name, round.(values; sigdigits=7)...), ','))
        end
        moving = report["production"]
        tail = (moving["steps"] ÷ 2):moving["steps"]
        before = mean(moving["paired_atmosphere_rms_m"][tail])
        after = mean(moving["paired_residual_rms_m"][tail])
        @assert after / before ≈ moving["trailing_mean_residual_ratio"] && after < before
        values = (1e9 * before, 1e9 * after, after / before)
        println(join((backend, side, training, "production", round.(values; sigdigits=7)..., ""), ','))
    end
end

summarize(ARGS[1])
