"""Read Nsight Systems SQLite and ROCprofiler CSV exports for this fixture."""

import argparse
import csv
from itertools import groupby
from pathlib import Path
import re
import sqlite3


LABELS = {
    "stage-frame", "adopt-commands", "stage-frame-pinned",
    "adopt-commands-pinned", "reset-boundary", "prepare-snapshot",
}
CUDA_APIS = {"cuMemcpyAsync", "cuStreamQuery", "cuEventSynchronize", "cuGraphLaunch"}
HIP_APIS = {"hipMemcpyWithStream", "hipMemcpyAsync", "hipStreamSynchronize", "hipGraphLaunch"}


def within(records, begin, end):
    return [row for row in records if begin <= row[1] < end]


def cuda_regions(path):
    with sqlite3.connect(path) as database:
        regions = database.execute(
            "SELECT text, start, end FROM NVTX_EVENTS WHERE end IS NOT NULL ORDER BY start"
        )
        api = database.execute(
            """SELECT s.value, a.start, a.end
               FROM CUPTI_ACTIVITY_KIND_RUNTIME a JOIN StringIds s ON a.nameId=s.id
               ORDER BY a.start"""
        ).fetchall()
        copies = database.execute(
            """SELECT d.label, m.start, m.end, m.streamId, m.bytes, s.label, t.label
               FROM CUPTI_ACTIVITY_KIND_MEMCPY m
               JOIN ENUM_CUDA_MEMCPY_OPER d ON m.copyKind=d.id
               JOIN ENUM_CUDA_MEM_KIND s ON m.srcKind=s.id
               JOIN ENUM_CUDA_MEM_KIND t ON m.dstKind=t.id
               ORDER BY m.start"""
        ).fetchall()
        for label, start, end in regions:
            if label not in LABELS:
                continue
            calls = [a for a in within(api, start, end) if a[0] in CUDA_APIS]
            recorded = within(copies, start, end)
            streams = "/".join(map(str, sorted({copy[3] for copy in recorded})))
            transfers = "; ".join(
                f"{direction} {size} B ({source} → {target})"
                for direction, _, _, _, size, source, target in recorded
            )
            yield label, calls, streams, "", transfers, "", ""


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def timed(records, name):
    return [(row[name], int(row["Start_Timestamp"]), int(row["End_Timestamp"])) for row in records]


def amd_regions(marker_file):
    def file(domain):
        return marker_file.with_name(marker_file.name.replace("marker_api", domain))

    markers = rows(marker_file)
    hip = timed(rows(file("hip_api")), "Function")
    hsa = timed(rows(file("hsa_api")), "Function")
    kernel = rows(file("kernel"))
    for label, start, end in timed(markers, "Function"):
        if label not in LABELS:
            continue
        calls = [a for a in within(hip, start, end) if a[0] in HIP_APIS]
        dispatches = [row for row in kernel if start <= int(row["Start_Timestamp"]) < end]
        streams = "/".join(sorted({row["Stream_Id"] for row in dispatches}))
        queues = "/".join(sorted({row["Queue_Id"] for row in dispatches}))
        waits = [a for a in within(hsa, start, end) if a[0] == "hsa_signal_wait_scacquire"]
        copies = [a for a in calls if "Memcpy" in a[0]]
        waits_in_copy = sum(any(begin <= w_start < finish for _, begin, finish in copies)
                            for _, w_start, _ in waits)
        copy_dispatches = sum(row["Kernel_Name"] == "__amd_rocclr_copyBuffer" for row in dispatches)
        yield label, calls, streams, queues, "", f"{waits_in_copy}/{len(waits)}", copy_dispatches


def groups(names):
    order = []
    for name, same in groupby(names):
        count = len(list(same))
        order.append(f"{name} ×{count}" if count > 1 else name)
    return " → ".join(order)


def write_summary(writer, backend, revision, regions):
    counts = {}
    for label, calls, streams, queues, transfers, hsa_waits, copy_dispatches in regions:
        names = [call[0] for call in calls]
        counts[label] = counts.get(label, 0) + 1
        writer.writerow([
            backend, revision, label, counts[label],
            sum("Memcpy" in name for name in names),
            sum("Synchronize" in name for name in names),
            names.count("cuStreamQuery") if backend == "cuda" else "",
            hsa_waits, streams, queues, transfers, copy_dispatches, groups(names),
        ])


def write_hip_streams(output, revision, logfile):
    lines = logfile.read_text().splitlines()
    handles = {}
    for line in lines:
        match = re.fullmatch(r"HIL_STREAM (\S+) ([0-9a-f]+)", line)
        if match:
            role, handle = match.groups()
            handles[int(handle, 16)] = role
    assert set(handles.values()) == {"pageable", "pinned", "snapshot"}, logfile

    seen = set()
    for line, symbol in zip(lines, lines[1:]):
        if line.startswith("HIL_REGION "):
            label = line.split()[1]
            first = label not in seen
            seen.add(label)
        elif line.startswith("HIL_API "):
            if " in section .text of " not in symbol or "libamdhip64" not in symbol:
                continue
            api, *fields, handle = line.split()[1:]
            actual = int(handle.split("=")[1], 16)
            expected = (
                "snapshot" if label == "prepare-snapshot"
                else "pinned" if label.endswith("-pinned")
                else "pageable"
            )
            assert handles[actual] == expected, (label, line, symbol)
            if first:
                output.writerow([revision, label, expected, api, " ".join(fields)])
    assert seen == LABELS, logfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace_root", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    with (args.output_directory / "trace-counts.csv").open("w", newline="") as counts, (
        args.output_directory / "hip-streams.csv"
    ).open("w", newline="") as streams:
        summary = csv.writer(counts, lineterminator="\n")
        summary.writerow(["backend", "revision", "region", "replay", "copy_api_calls",
                          "synchronization_api_calls", "cuda_stream_queries",
                          "hsa_signal_waits_inside_copy/total", "stream_ids", "hsa_queue_ids",
                          "cuda_transfers", "amdgpu_copy_dispatches", "host_api_order"])
        hip_streams = csv.writer(streams, lineterminator="\n")
        hip_streams.writerow(["revision", "region", "prepared_stream", "hip_api", "copy_arguments"])
        for revision in ("baseline", "optimized"):
            write_summary(summary, "cuda", revision,
                          cuda_regions(args.trace_root / f"trace-{revision}-cuda" / "hil.sqlite"))
            (marker,) = (args.trace_root / f"trace-{revision}-amdgpu").rglob("*marker_api_trace.csv")
            write_summary(summary, "amdgpu", revision, amd_regions(marker))
            write_hip_streams(hip_streams, revision, args.trace_root / f"hip-streams-{revision}.log")


if __name__ == "__main__":
    main()
