#!/usr/bin/env python3
"""Summarize the successful SPIDERS process directories named on the CLI."""
import argparse
from array import array
from collections import defaultdict
import csv
import math
from pathlib import Path
from statistics import median
import tomllib


def percentile(samples, fraction):
    return sorted(samples)[math.ceil(len(samples) * fraction) - 1]


def timing_row(samples):
    return dict(
        frames=len(samples),
        p50_ms=median(samples) / 1e6,
        p90_ms=percentile(samples, .90) / 1e6,
        p95_ms=percentile(samples, .95) / 1e6,
        p99_ms=percentile(samples, .99) / 1e6,
        max_ms=max(samples) / 1e6,
    )


def read_fields(directory):
    return {field.name: field for field in directory.glob("field-*.bin")}


def field_delta(actual_path, reference_path):
    actual, reference = actual_path.read_bytes(), reference_path.read_bytes()
    if actual == reference:
        return 0.0, 0.0, True
    samples, expected = array("f"), array("f")
    samples.frombytes(actual)
    expected.frombytes(reference)
    assert len(samples) == len(expected) == 2 * 1024**2
    difference = math.fsum((a - b) ** 2 for a, b in zip(samples, expected))
    actual_energy = math.fsum(sample**2 for sample in samples)
    reference_energy = math.fsum(sample**2 for sample in expected)
    return (
        math.sqrt(difference / reference_energy),
        abs(actual_energy - reference_energy) / reference_energy,
        False,
    )


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    cli.add_argument("runs", nargs="+", type=Path)
    args = cli.parse_args()
    timings, allocations, comparisons, fields, admission = [], [], [], [], []
    pooled = defaultdict(list)
    saved = {}
    for run in args.runs:
        order = (run / "order.log").read_text().splitlines()
        assert order[-1].endswith("exit=0"), run
        with (run / "run.toml").open("rb") as stream:
            replay = tomllib.load(stream)
        exec_stats = replay["prefix_execution"]
        backend, variant = replay["backend"], exec_stats["variant"]
        run_id = dict(run=run.name, backend=backend, variant=variant)
        assert exec_stats["uses_prepared_prefix"] == (backend != "cpu" and variant == "candidate")
        assert exec_stats["capture_nodes"] == (0 if backend == "cpu" else 4)
        source_checkout = Path(replay["package_source"]).parent.parent
        assert (source_checkout == run.parent / "candidate") == (variant == "candidate")
        admission.append(dict(
            **run_id,
            prefix_operations=replay["prefix_operations"],
            captures=exec_stats["capture_nodes"],
            prepared=exec_stats["uses_prepared_prefix"],
            forced_amdgpu=exec_stats["forced_amdgpu"],
            segments=exec_stats["segment_count"],
            subpropagations=exec_stats["propagation_count"],
            multipliers=exec_stats["multiplier_count"],
            cache_bytes=exec_stats["cache_bytes"],
            runtime_opd_steps="|".join(map(str, exec_stats["runtime_step_indices"])),
            independent_prepared="|".join(map(str, exec_stats["independent_prepared"])),
        ))
        if "elapsed_ns" in replay:
            samples = replay["elapsed_ns"]
            timings.append(dict(**run_id, started_utc=order[0].split()[0], **timing_row(samples)))
            pooled[backend, variant].extend(samples)
            probes = replay["allocations"]
            assert len(probes) == 32
            allocations.extend(dict(**run_id, sequence=probe["sequence"], host_bytes=probe["host_bytes"],
                host_allocations=probe["host_allocations"], device_bytes=probe["device_bytes"],
                device_allocations=probe["device_allocations"]) for probe in probes)
        assert len(replay["comparisons"]) == 19 and len(replay["field_comparisons"]) == 5
        for stats in replay["comparisons"]:
            comparisons.append(dict(**run_id, sequence=stats["sequence"], shared=stats["shared"],
                product=stats["product"], path=stats["path"], phase=stats["phase"],
                image_error=stats["image_error"], flux_error=stats["flux_error"],
                total=stats["total"], reference=stats["reference"]))
        for stats in replay["field_comparisons"]:
            fields.append(dict(**run_id, sequence=stats["sequence"], shared=stats["shared"],
                plane=stats["plane"], path=stats["path"], field_error=stats["field_error"],
                flux_error=stats["flux_error"], reference=stats["reference"],
                sensitivity=stats.get("sensitivity", "")))
        saved_fields = read_fields(run)
        if saved_fields:
            assert len(saved_fields) == 5
            assert (backend, variant) not in saved, (backend, variant)
            saved[backend, variant] = saved_fields
    paired = []
    for backend in ("cpu", "cuda", "amdgpu"):
        if (backend, "baseline") not in saved or (backend, "candidate") not in saved:
            continue
        baseline, candidate = saved[backend, "baseline"], saved[backend, "candidate"]
        assert baseline.keys() == candidate.keys()
        for name, reference in sorted(baseline.items()):
            rel_l2, rel_energy, identical = field_delta(candidate[name], reference)
            paired.append(dict(backend=backend, sample=name.removeprefix("field-").removesuffix(".bin"),
                relative_l2=rel_l2, relative_energy=rel_energy, identical=identical))
    write_csv(args.output / "frame-blocks.csv", timings)
    write_csv(args.output / "frame-summary.csv", [dict(backend=backend, variant=variant, **timing_row(samples))
        for (backend, variant), samples in sorted(pooled.items())])
    write_csv(args.output / "frame-allocations.csv", allocations)
    write_csv(args.output / "image-comparisons.csv", comparisons)
    write_csv(args.output / "field-comparisons.csv", fields)
    write_csv(args.output / "field-deltas.csv", paired)
    write_csv(args.output / "admission.csv", admission)


if __name__ == "__main__":
    main()
