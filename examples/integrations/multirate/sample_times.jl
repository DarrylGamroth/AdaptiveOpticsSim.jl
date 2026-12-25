function quantiles(samples)
    times = sort(samples)
    n = length(times)
    median_ns = (times[cld(n, 2)] + times[fld(n, 2) + 1]) / 2
    return (; median_ns, p95_ns=times[cld(95n, 100)], p99_ns=times[cld(99n, 100)],
        max_ns=last(times))
end
