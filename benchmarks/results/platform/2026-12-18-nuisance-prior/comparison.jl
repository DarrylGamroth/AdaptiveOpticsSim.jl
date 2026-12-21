# Keep correlated windows together. A zero estimate incurs the RMS of
# the actual sampled signal, which for drift differs from its peak.
function compare_skies(folder)
    table = read_rows(joinpath(folder, "windows.csv"))
    open(joinpath(folder, "skies.csv"), "w") do io
        println(io, "seed,branch,selection,nuisance,case,mode,no_correction_nm," *
            "false_signal_nm,clean_nm,paired_nm,noise_nm,expected_nm,noise_ratio")
        rms(rows, i) = sqrt(mean(row -> abs2(parse(Float64, row[i])), rows))
        for seed in TEST_SKIES, b in BRANCHES, j in 1:2
            case = CASES[j+1]
            slot = owned(b)[j]
            values = [injection(sample_step(r, k), case)[slot]
                for r in 1:ROTATIONS, k in 1:STRATA]
            uncorrected = sqrt(mean(abs2, values))
            block = filter(table) do row
                row[1] == string(seed) && row[3] == string(b) && row[6] == string(case)
            end
            baseline = filter(row -> row[4] == "base", block)
            @assert length(baseline) == ROTATIONS
            for selection in unique(row[4] for row in block)
                rows = filter(row -> row[4] == selection, block)
                @assert length(rows) == ROTATIONS
                gains = rms(rows, 11) / rms(baseline, 11)
                scores = [rms(rows, i) for i in 8:12]
                fields = (seed, b, selection, first(rows)[5], case, probe_ids[slot])
                println(io, join((fields..., uncorrected, scores..., gains), ','))
            end
        end
    end
end
