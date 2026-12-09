"""Report kernels and host waits inside each marked external-pupil submission."""

import csv
import sys
from pathlib import Path

from summarize import amd_trace, cuda_trace, in_range


def main():
    root, workload, *revisions = sys.argv[1:]
    stem, routes = {"two-branch": ("trace", ("matched", "fallback")),
                    "spiders": ("spiders", ("spiders_matched",))}[workload]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["workload", "revision", "backend", "route", "sample", "equality_kernels", "host_waits"])
    for revision in revisions:
        for backend, read, wait in (("cuda", cuda_trace, "cuEventSynchronize"),
                                    ("amd", amd_trace, "hipStreamSynchronize")):
            markers, apis, kernels, _, _ = read(Path(root) / f"{stem}-{revision}-{backend}")
            for route in routes:
                samples = sorted((start, end) for name, start, end in markers if name == route)
                if len(samples) != 4:
                    raise ValueError(f"expected four {route} samples, found {len(samples)}")
                for i, (start, end) in enumerate(samples, 1):
                    comparisons = sum("shared_train_equal" in k[0] for k in in_range(kernels, start, end))
                    waits = sum(a[0] == wait for a in in_range(apis, start, end))
                    writer.writerow([workload, revision, backend, route, i, comparisons, waits])


if __name__ == "__main__":
    main()
