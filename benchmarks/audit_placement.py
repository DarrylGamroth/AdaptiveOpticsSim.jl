"""Audit independently timed plan and oracle processes for the phase 6.7 matrix."""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import median

from compare_shape_calibration import count, key, records, stats


def require(condition, message):
    if not condition:
        raise ValueError(message)


def grouped(path):
    groups = defaultdict(list)
    if path.is_file():
        for row in records(path):
            for field in ("peak", "host_peak"):
                require(0 <= int(row.get(field, 0)) <= 8 * 2**30, "memory guard failed")
            groups[key(row)].append(row)
    return groups


def series(rows, n, first=0):
    require([int(r["trial"]) for r in rows] == list(range(first, first + n)),
            "incomplete or reordered trials")
    values = [int(r["ns"]) for r in rows]
    require(min(values) > 0, "nonpositive elapsed time")
    return values


def sample_groups(directory, n):
    result = defaultdict(dict)
    storage = grouped(directory / "storage.csv")
    for source, events in (("samples", "events"), ("readers", "reader_events")):
        checks = grouped(directory / (events + ".csv"))
        for case, rows in grouped(directory / (source + ".csv")).items():
            modes = defaultdict(list)
            for row in rows:
                modes[row["mode"]].append(row)
                require(row.get("seed", "29") == "29" and float(row.get("relative", 0)) <= 8e-4,
                        "wrong qualification seed or image mismatch")
                if source == "readers":
                    copies = 0 if row["mode"] == "device" else 60
                    require(int(row["copies"]) == copies and int(row["refreshes"]) == 60,
                            "reader activity mismatch")
            require("device" in modes and sorted(r["mode"] for r in checks[case]) ==
                    sorted(set(modes) - {"device"}), "missing event audit")
            for row in checks[case]:
                require(float(row["relative"]) <= 8e-4, "event mismatch")
                if source == "readers":
                    require(int(row["closes"]) == (6 if case[0] == "cameras" else 15),
                            "wrong shutter count")
            if source == "samples":
                refreshes = count(case[3], 10_000_000)
                require(sorted(r["mode"] for r in storage[case]) == sorted(modes),
                        "missing storage measurements")
                for row in storage[case]:
                    size = case[1]**2 * 4 if row["mode"].startswith("host_") else 0
                    require(int(row["count"]) == refreshes and row["seed"] == "29"
                            and int(row["pupil_bytes"]) == refreshes * size, "wrong traffic")
            result[case] = {m: stats(series(group, n + 1)[1:]) for m, group in modes.items()}
    return result


def estimate_parts(selection, samples, probes, costs, n):
    case = key(selection)
    phases = defaultdict(list)
    for row in samples:
        phase = row["phase"]
        horizon = 2_000_000 if phase == "prefix" else 10_000_000
        require(row["seed"] == "17" and int(row["count"]) == count(case[3], horizon),
                "training seed or activation mismatch")
        require(int(row["stop_ns"]) == horizon - (phase == "prefix"), "wrong horizon")
        require(phase == "prefix" or row["mode"] == "device", "unexpected full challenger")
        phases[phase].append(row)
    series(phases["initial"], 1)
    warm = series(phases["warm"], int(selection["warm"]), 1)
    require(10 <= len(warm) <= 30 and not len(warm) % 5, "invalid warmup length")
    for i in range(10, len(warm) + 1, 5):
        a, b = median(warm[i-10:i-5]), median(warm[i-5:i])
        stable = abs(b - a) <= 0.02 * a
        require(not stable or i == len(warm), "continued after convergence")
    require((stable or len(warm) == 30) and stable == (selection["stable"] == "true"),
            "inconsistent stability decision")
    control = stats(series(phases["control"], 20, 1))
    parts = {}
    for row in costs:
        name = row["name"]
        require(row["status"] == selection["status"] and row["key"] == selection["key"]
                and name not in parts, "mismatched probe evidence")
        values = tuple(float(row[k]) for k in ("median_ns", "p95_ns", "mad_ns"))
        if selection["status"] == "hit":
            require(not phases["prefix"] and not probes, "hit repeated the search")
        else:
            if case[0] == "feedback":
                def prefix(mode):
                    return series([r for r in phases["prefix"] if r["mode"] == mode], 10)[1:]
                data = [(b - a) / count(case[3], 2_000_000)
                        for a, b in zip(prefix("device"), prefix(name))]
            else:
                data = series([r for r in probes if name == (r["name"] if r["name"] == "opd"
                              else r["name"] + "_" + r["target"])], n, 1)
            center = median(data)
            reference = center, sorted(data)[math.ceil(0.95 * len(data)) - 1], median(
                abs(x - center) for x in data)
            require(all(math.isclose(a, b, abs_tol=1e-8) for a, b in zip(reference, values)),
                    "probe summary does not match raw samples")
        parts[name] = values[:2]
    return control, parts


def prediction(case, mode, control, parts, usable):
    if case[0] == "feedback":
        delta = parts[mode][0] if usable else 0
        center = control[0] + count(case[3], 10_000_000) * delta
        return center, center * (control[1] / control[0])
    terms = [control]
    for reader in ("fast", "slow"):
        host = mode in ("host_both", "host_" + reader)
        terms.append(parts[reader + ("_host" if host else "_device")])
    if mode != "device":
        terms.append(parts["opd"])
    return tuple(map(sum, zip(*terms)))


def beats(pair, control):
    return all(a <= 0.95 * b for a, b in zip(pair, control))


def audit_case(selection, forecasts, control, parts, short, full):
    case = key(selection)
    usable = selection["usable"] == "true"
    reliable = selection["stable"] == "true" and usable
    size = case[1] ** 2 * 4
    choices = defaultdict(dict)
    require(len(forecasts) == 2 * len(full) == len({(r["budget"], r["mode"])
                                                   for r in forecasts}), "duplicate forecast")
    for row in forecasts:
        mode, budget = row["mode"], int(row["budget"])
        forecast = prediction(case, mode, control, parts, usable)
        require(all(math.isclose(t, float(row[k])) for t, k in zip(forecast, ("median_ns", "p95_ns"))),
                "forecast differs from calibration")
        cut = size if mode.startswith("host_") else 0
        require(int(row["cut"]) == cut and int(row["total"]) == cut * count(case[3], 10_000_000)
                and max(int(row["host"]), int(row["device"])) <= 8 * 2**30
                and (row["reason"] == "eligible") == (cut <= budget), "admission mismatch")
        require((row["retained"] == "true") == (mode in ("device", row["selected"])),
                "wrong retention rule")
        if row["reason"] == "eligible":
            choices[budget][mode] = forecast
    require(set(choices) == {size - 1, size} and set(choices[size]) == set(full),
            "incomplete budget or oracle")
    require(set(short) == {r["mode"] for r in forecasts if r["retained"] == "true"},
            "shortlist differs from forecast")
    checks = []
    for budget, estimates in choices.items():
        challengers = [m for m in estimates if reliable and beats(estimates[m], estimates["device"])]
        chosen = min(challengers, key=lambda m: estimates[m][0], default="device")
        require(all(r["selected"] == chosen for r in forecasts if int(r["budget"]) == budget),
                "selection differs from forecast")
        regret = full[chosen][0] / min(full[m][0] for m in estimates) - 1
        promotion = chosen == "device" or beats(full[chosen], full["device"])
        confirmed = chosen == "device" or beats(short[chosen], short["device"])
        inversions = [sum(full[a][i] < 0.95 * full[b][i] and estimates[a][i] > estimates[b][i]
                          for a in estimates for b in estimates) for i in (0, 1)]
        for mode, estimate in estimates.items():
            m, t = [abs(a / b - 1) for a, b in zip(estimate, full[mode])]
            passed = (reliable and m <= 0.10 and t <= 0.15 and regret <= 0.05
                      and promotion and confirmed and not any(inversions))
            checks.append(dict(budget=budget, mode=mode, selected=chosen, regret=regret,
                               median_inversions=inversions[0], tail_inversions=inversions[1],
                               promotion=promotion, confirmed=confirmed, median_error=m,
                               tail_error=t, passed=passed, median_ns=full[mode][0],
                               p95_ns=full[mode][1]))
    require(all(c["confirmed"] for c in checks) == (selection["confirmed"] == "true"),
            "qualification mismatch")
    require(len(short) == int(selection["retained"]) and len(full) == int(selection["eligible"]),
            "wrong placement counts")
    return checks


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: str(v).lower() if isinstance(v, bool) else v for k, v in row.items()})


def audit(plan, oracle, output):
    run, = records(plan / "matrix.csv")
    exhaustive, = records(oracle / "matrix.csv")
    require(run["mode"] == "plan" and exhaustive["mode"] == "oracle"
            and run["n"] == exhaustive["n"] and run["rotation"] == exhaustive["rotation"],
            "unmatched processes")
    n = int(run["n"])
    short = sample_groups(plan / "shortlist", n)
    full = sample_groups(oracle, n)
    times = grouped(oracle / "oracle.csv")
    calibration = grouped(plan / "calibration.csv")
    probes = grouped(plan / "probes.csv")
    costs = grouped(plan / "costs.csv")
    forecasts = grouped(plan / "forecasts.csv")
    selections = list(records(plan / "selection.csv"))
    require(max(int(r["host_peak"]) for r in (run, exhaustive)) <= 8 * 2**30, "excess RSS")
    require(len(selections) == len(full) == 22 and set(full) == set(short)
            and sum(map(len, full.values())) == 97 and n == 40
            and [key(s) for s in selections] == list(times), "incomplete or mismatched matrix")
    coverage, comparisons = [], []
    for selection in selections:
        case = key(selection)
        control, parts = estimate_parts(selection, calibration[case], probes[case], costs[case], n)
        checks = audit_case(selection, forecasts[case], control, parts, short[case], full[case])
        tag = {k: selection[k] for k in ("topology", "grid", "path", "period")}
        comparisons.extend({**tag, **row} for row in checks)
        passed = (all(row["passed"] for row in checks) and int(selection["clock_bytes"]) == 0
                  and 2 * len(short[case]) <= len(full[case]))
        coverage.append(dict(**selection, oracle_s=times[case][0]["oracle_s"], passed=passed))
    output.mkdir(parents=True, exist_ok=True)
    write(output / "coverage.csv", coverage)
    write(output / "checks.csv", comparisons)
    print(plan.name, "cases", sum(r["passed"] for r in coverage), "/", len(coverage),
          "hits", sum(r["status"] == "hit" for r in coverage),
          "retained", sum(map(len, short.values())), "/", sum(map(len, full.values())),
          "wall seconds", run["time"], "vs", exhaustive["time"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("oracle", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    audit(args.plan, args.oracle, args.output)
