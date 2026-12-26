"""Compare phase 6.6 and frozen 6.5 forecasts on the same exhaustive replays."""

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median


TRAINING = Path(__file__).parent / "results/platform/2026-12-25-cuda-placement"


def records(path):
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def stats(samples):
    if len(samples) < 20 or min(samples) <= 0:
        raise ValueError("need at least 20 positive timings for p95")
    return median(samples), sorted(samples)[math.ceil(0.95 * len(samples)) - 1]


def key(row):
    return (row.get("topology", "feedback"), int(row["grid"]), row["path"], int(row["period"]))


def count(period, horizon):
    source = set(range(0, horizon, period))
    return len(source.union(range(700_000, horizon, 500_000)))


def training(backend):
    times = defaultdict(list)
    for name in (("gate", "repeat") if backend == "cuda" else ("amdgpu",)):
        for row in records(TRAINING / name / "samples.csv"):
            if row["seed"] == "17" and int(row["trial"]) > 0:
                times[key(row), row["mode"]].append(int(row["ns"]))
    return {k: stats(v) for k, v in times.items()}


def area_forecast(data, case, mode):
    _, grid, path, period = case

    def blend(a, b, fraction):
        if not 0 <= fraction <= 1:
            raise ValueError("outside phase 6.5 calibration range")
        return tuple(x + (y - x) * fraction for x, y in zip(a, b))

    def at(size):
        def sample(t):
            return data[("feedback", size, path, t), mode]

        weight = (count(period, 10_000_000) - 59) / 40
        return blend(sample(250_000), sample(125_000), weight)

    return blend(at(64), at(128), (grid**2 - 64**2) / (128**2 - 64**2))


def measurements(directory):
    calibrated = defaultdict(list)
    for row in records(directory / "calibration.csv"):
        case = key(row)
        stop = int(row["stop_ns"])
        expected = count(case[3], 2_000_000 if stop == 1_999_999 else 10_000_000)
        if row["seed"] != "17" or int(row["count"]) != expected:
            raise ValueError(f"wrong training seed or activation count for {case}")
        if stop != 1_999_999 and (stop != 10_000_000 or row["mode"] != "device"):
            raise ValueError("only the control may have a complete training trajectory")
        if int(row["trial"]) > 0:
            series = calibrated[case, row["mode"], stop]
            if int(row["trial"]) != len(series) + 1:
                raise ValueError("unpaired training trial")
            series.append(int(row["ns"]))
    probes = defaultdict(list)
    for row in records(directory / "probes.csv"):
        probes[key(row), row["name"], row["target"]].append(int(row["ns"]))
    return calibrated, probes


def shape_forecast(data, case, mode):
    controls = data[case, "device", 10_000_000]
    if len(controls) != 20:
        raise ValueError("missing control samples")
    center, tail = stats(controls)
    if case[0] != "feedback":
        return center, tail
    reference = data[case, "device", 1_999_999]
    alternative = data[case, mode, 1_999_999]
    if len(reference) != 9 or len(alternative) != 9:
        raise ValueError("incomplete prefix block")
    change = median(b - a for a, b in zip(reference, alternative))
    forecast = center + change * count(case[3], 10_000_000) / count(case[3], 2_000_000)
    return forecast, forecast * tail / center


def readers(probes, case, mode):
    if case[0] == "feedback":
        return 0, 0
    components = []
    for reader in ("fast", "slow"):
        host = mode in ("host_both", "host_" + reader)
        components.append(stats(probes[case, reader, "host" if host else "device"]))
    if mode != "device":
        components.append(stats(probes[case, "opd", "host"]))
    return tuple(map(sum, zip(*components)))


def compare(directory, backend, writer):
    historical = training(backend)
    calibration, probes = measurements(directory)
    actual = defaultdict(list)
    for file in ("samples.csv", "readers.csv"):
        for row in records(directory / file):
            if row.get("seed", "29") != "29":
                raise ValueError("training sample in the held-out timings")
            if int(row["trial"]) > 0:
                series = actual[key(row), row["mode"]]
                if int(row["trial"]) != len(series) + 1:
                    raise ValueError("incomplete or repeated held-out trial")
                series.append(int(row["ns"]))
    seen = set()
    for row in records(directory / "forecasts.csv"):
        case, mode = key(row), row["mode"]
        driver = mode if case[0] == "feedback" else "device"
        extra = readers(probes, case, mode)
        old = tuple(map(sum, zip(area_forecast(historical, case, driver), extra)))
        new = tuple(map(sum, zip(shape_forecast(calibration, case, driver), extra)))
        for value, field in zip(new, ("median_ns", "p95_ns")):
            if not math.isclose(value, float(row[field])):
                raise ValueError(f"cannot reproduce {case} {mode} {field}")
        if (case, mode) in seen:
            continue
        seen.add((case, mode))
        observed = stats(actual[case, mode])
        errors = [abs(x / y - 1) for pair in (old, new) for x, y in zip(pair, observed)]
        writer.writerow((*case, mode, *observed, *old, *new, *errors))
    if not seen or seen != set(actual):
        raise ValueError("forecasts and oracle do not cover the same placements")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backend", choices=("cuda", "amdgpu"))
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("topology", "grid", "path", "period", "mode", "median_ns", "p95_ns",
                     "area_median_ns", "area_p95_ns", "shape_median_ns", "shape_p95_ns",
                     "area_median_error", "area_p95_error", "shape_median_error", "shape_p95_error"))
    compare(args.directory, args.backend, writer)


if __name__ == "__main__":
    main()
