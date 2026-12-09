"""Collect validation launches, transfer calls and waits from exported GPU traces."""

import csv
import sqlite3
import sys
from collections import Counter
from pathlib import Path


PHASES = {"validate", "no-emission", "emission"}
MARKERS = PHASES | {"emit-first", "emit-second"}
VALIDATION_KERNEL = "validate_external_intensity_kernel"


def cuda_trace(path):
    uri = (path / "external-pupil.sqlite").resolve().as_uri()
    with sqlite3.connect(f"{uri}?mode=ro", uri=True) as database:
        markers = database.execute("SELECT text, start, end FROM NVTX_EVENTS").fetchall()
        apis = database.execute(
            """SELECT s.value, a.start, a.end, a.correlationId
               FROM CUPTI_ACTIVITY_KIND_RUNTIME a JOIN StringIds s ON a.nameId=s.id"""
        ).fetchall()
        kernels = database.execute(
            """SELECT s.value, k.start, k.end
               FROM CUPTI_ACTIVITY_KIND_KERNEL k JOIN StringIds s ON k.shortName=s.id"""
        ).fetchall()
        status_ids = {
            row[0] for row in database.execute(
                """SELECT m.correlationId FROM CUPTI_ACTIVITY_KIND_MEMCPY m
                   JOIN ENUM_CUDA_MEMCPY_OPER d ON m.copyKind=d.id
                   WHERE m.bytes=1 AND d.label='Device-to-Host'"""
            )
        }
    return markers, apis, kernels, [], lambda call: call[3] in status_ids and "Memcpy" in call[0]


def csv_rows(path, part):
    (filename,) = path.rglob(f"*{part}_trace.csv")
    with filename.open() as source:
        return list(csv.DictReader(source))


def amd_rows(path, part, field):
    return [(r[field], int(r["Start_Timestamp"]), int(r["End_Timestamp"]), r["Correlation_Id"])
            for r in csv_rows(path, part)]


def amd_trace(path):
    markers = [r[:3] for r in amd_rows(path, "marker_api", "Function")]
    apis = amd_rows(path, "hip_api", "Function")
    kernels = [r[:3] for r in amd_rows(path, "kernel", "Kernel_Name")]
    hsa = amd_rows(path, "hsa_api", "Function")
    # This fixture stages pupils, overlaps, and detector arrays through
    # hipMemcpyWithStream. Validation flags use hipMemcpyAsync.
    return markers, apis, kernels, hsa, lambda call: call[0] == "hipMemcpyAsync"


def in_range(records, start, end):
    return sorted((record for record in records if start <= record[1] < end),
                  key=lambda record: record[1])


def summarized_regions(markers, apis, kernels, hsa, is_status):
    markers = sorted((marker for marker in markers if marker[0] in MARKERS),
                     key=lambda marker: marker[1])
    repetitions = Counter()
    for phase, start, end in markers:
        if phase not in PHASES:
            continue
        repetitions[phase] += 1
        calls = in_range(apis, start, end)
        status = [call for call in calls if is_status(call)]
        sync = [call for call in calls if "Synchronize" in call[0]]
        # Interim polling, event records and settings calls are not submissions.
        submissions = [call for call in calls
                       if any(token in call[0] for token in ("Launch", "Memcpy", "Synchronize"))]
        status_sync = sum(is_status(left) and "Synchronize" in right[0]
                          for left, right in zip(submissions, submissions[1:]))
        validation = [kernel for kernel in in_range(kernels, start, end)
                      if VALIDATION_KERNEL in kernel[0]]
        assert len(validation) == len(status), (phase, validation, status)
        emit = next((m for m in in_range(markers, start, end) if m[0] == "emit-first"), None)
        after_emit = sum(call[1] > emit[2] for call in status) if emit else 0
        signal_waits = [call for call in in_range(hsa, start, end)
                        if call[0] == "hsa_signal_wait_scacquire"]
        waits_inside_status = sum(any(a[1] <= w[1] < a[2] for a in status)
                                  for w in signal_waits)
        yield [phase, repetitions[phase], len(validation), len(status), status_sync,
               len(sync) - status_sync, sum("GraphLaunch" in call[0] for call in calls),
               sum("Memcpy" in call[0] for call in calls) - len(status), after_emit,
               waits_inside_status if hsa else "", len(signal_waits) if hsa else ""]
    assert repetitions == {phase: 4 for phase in PHASES}, repetitions


def main():
    root = Path(sys.argv[1])
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["backend", "revision", "phase", "replay", "validation_kernels",
                     "status_copies", "sync_after_status_copy", "other_sync_calls",
                     "graph_launch_calls", "other_copy_calls", "status_copies_after_first_callback",
                     "hsa_waits_inside_status_copy", "hsa_waits_total"])
    for revision in sys.argv[2:]:
        for backend, read in (("cuda", cuda_trace), ("amdgpu", amd_trace)):
            trace = read(root / f"trace-{revision}-{backend}")
            for row in summarized_regions(*trace):
                writer.writerow([backend, revision, *row])


if __name__ == "__main__":
    main()
