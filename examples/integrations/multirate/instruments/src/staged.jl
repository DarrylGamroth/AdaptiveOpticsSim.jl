const EXPECTED_FRAMES = 10 * FRAMES

function serial_definition(build, directory, wisdom)
    @assert FFTW.get_num_threads() == BLAS.get_num_threads() == 1
    restore_plans!(directory, wisdom) || error("lost serial planning data")
    return build().definition
end

function staged!(data, directory, cache, baseline, plans=optimized_plans!(cache, baseline);
        candidates=CANDIDATES, max_cores=4)
    if !plans.hit
        restore_plans!(directory, baseline.wisdom) || error("lost serial planning data")
    end
    key = baseline.identity * bytes2hex(plans.generation)
    # Rebuild even nested plant owners under the original serial wisdom
    # before the scheduler prepares a retry. Never copy suspect plans.
    serial_factory() = serial_definition(() -> load_plant(data.spec), directory, baseline.wisdom)
    result = try
        compare_policy!((; data..., serial_factory), :staged, nothing, cache, key, nothing;
            candidates, max_cores)
    finally
        # A numerical rejection is exceptional. Diagnose it with the original
        # serial plans, even when the independent serial retry also failed.
        if any(a -> !iszero(a.mismatch), data.attempts)
            restore_plans!(directory, baseline.wisdom) || error("cannot restore serial plans")
            direct = reference(data.spec, data.n)
            i, changed = compare_history(direct, baseline.hashes, data.n)
            iszero(i) || error("serial reference drift at exposure $i in $changed")
        end
    end
    snapshot = plans.snapshot
    if result.source === :miss || length(data.attempts) > 1
        bytes = [plans.generation; export_plans(cache)]
        write_record(plans.path, baseline.identity, bytes)
        snapshot = bytes2hex(sha256(bytes))
    end
    return (; result..., snapshot)
end
