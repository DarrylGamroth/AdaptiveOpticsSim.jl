"""Reduce rocprofv3 ranges for the GPI2 optical-reference graph."""
import csv
import sys
from pathlib import Path

root = Path(sys.argv[1])


def events(kind):
    with (root / f"replay_{kind}_trace.csv").open() as f:
        for row in csv.DictReader(f):
            name = row.get("Function", row.get("Kernel_Name"))
            yield int(row["Start_Timestamp"]), int(row["End_Timestamp"]), name


kernels = sorted(events("kernel"))
hip = list(events("hip_api"))
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(("case", "launches", "syncs", "kernels", "wall_ms", "kernel_ms",
              "gaps_ms", "max_gap_ms", "modulate_ms", "packed_fft_ms",
              "padded_transpose_ms", "forward_ms", "mask_ms", "inverse1_ms",
              "transpose_ms", "inverse2_ms", "intensity_ms", "remaining_kernels_ms"))
for start, end, label in events("marker_api"):
    if label not in ("single", "dual", "eight", "ten"):
        continue
    calls = [name for a, b, name in hip if start <= a < end]
    frame = [(a, b, name) for a, b, name in kernels if start <= a < end]
    assert all(start <= a < b <= end for a, b, _ in frame)
    gaps = [right[0] - left[1] for left, right in zip(frame, frame[1:])]
    assert min(gaps) >= 0
    batch = next(i for i, row in enumerate(frame)
                 if row[2].startswith("gpu_pyramid_modulation_batch_kernel_"))
    expected = ("gpu_pyramid_modulation_batch_kernel_", "fft_rtc_fwd_len_960",
                "gpu_transpose_fft_planes", "fft_rtc_fwd_len_960",
                "gpu_pyramid_modulation_batch_mask", "fft_rtc_back_len_960",
                "gpu_transpose_fft_planes", "fft_rtc_back_len_960",
                "gpu_pyramid_modulation_batch_intensity")
    for offset, prefix in enumerate(expected):
        assert frame[batch + offset][2].startswith(prefix)
    durations = [b - a for a, b, _ in frame]
    pyramid = durations[batch:batch + len(expected)]
    total = sum(durations)
    times = (end - start, total, sum(gaps), max(gaps), *pyramid, total - sum(pyramid))
    out.writerow((label, calls.count("hipGraphLaunch"), calls.count("hipStreamSynchronize"),
                  len(frame), *(t / 1e6 for t in times)))
