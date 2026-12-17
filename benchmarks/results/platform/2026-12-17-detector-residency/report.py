"""Summarize the five named, synchronized detector ranges from transfers.jl."""
import csv
from pathlib import Path
import sqlite3
import sys

root = Path(sys.argv[1])
stages = ("counter", "caller_rng", "correction", "adc", "captured")


def hip_trace(kind):
    with (root / "trace" / f"detector_{kind}_trace.csv").open() as f:
        for row in csv.DictReader(f):
            yield (int(row["Start_Timestamp"]), int(row["End_Timestamp"]),
                   row.get("Function", row.get("Kernel_Name")))


def radeon():
    calls = list(hip_trace("hip_api"))
    kernels = list(hip_trace("kernel"))
    for start, end, name in hip_trace("marker_api"):
        if name in stages:
            functions = [f for t, _, f in calls if start <= t < end]
            yield (name, sum(start <= t < end for t, _, _ in kernels),
                   sum(f.startswith("hipMemcpy") for f in functions),
                   functions.count("hipGraphLaunch"))


def nvidia():
    db = sqlite3.connect(f"file:{root / 'detector.sqlite'}?mode=ro", uri=True)
    for name, start, end in db.execute(
            "SELECT text,start,end FROM NVTX_EVENTS WHERE end IS NOT NULL ORDER BY start"):
        if name in stages:
            def count(table):
                return db.execute(
                    f"SELECT count(*) FROM {table} WHERE start >= ? AND start < ?",
                    (start, end)).fetchone()[0]

            launches = db.execute(
                "SELECT count(*) FROM CUPTI_ACTIVITY_KIND_RUNTIME "
                "JOIN StringIds ON id=nameId WHERE start >= ? AND start < ? "
                "AND value LIKE 'cuGraphLaunch%'", (start, end)).fetchone()[0]
            yield (name, count("CUPTI_ACTIVITY_KIND_KERNEL"),
                   count("CUPTI_ACTIVITY_KIND_MEMCPY"), launches)


writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(("backend", "stage", "kernels", "copies", "graph_launches"))
for backend, records in (("amdgpu", list(radeon())), ("cuda", list(nvidia()))):
    assert tuple(record[0] for record in records) == stages
    for stage, kernels, copies, launches in records:
        assert kernels > 0 and launches == int(stage == "captured")
        if stage in ("counter", "adc", "captured"):
            assert copies == 0
        writer.writerow((backend, stage, kernels, copies, launches))
