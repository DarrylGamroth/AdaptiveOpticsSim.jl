"""Report raw medians, paired changes and worst errors from paired.jl."""
import csv
from pathlib import Path
from statistics import median
import sys

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent


def records(name):
    with (root / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def compare(rows, modes, metric):
    blocks = [{row["pair"]: metric(row) for row in rows if row["mode"] == mode}
              for mode in modes]
    before, after = blocks
    assert len(rows) == 2 * len(before)
    assert before.keys() == after.keys()
    ratios = [after[k] / before[k] for k in before]
    return (f"{median(before.values()):.4f} → {median(after.values()):.4f} ms"
            f"  {100 * (median(ratios) - 1):+.1f}%  faster {sum(r < 1 for r in ratios)}/{len(ratios)}")


def elapsed(row):
    return median(map(int, row["ns"].split())) / 1e6


for name in sys.argv[2:] or ["cpu", "cu", "amd"]:
    times = records(name)
    prep = records(name + "-reuse")
    assert len(times) == 48 and len(prep) > 0 and len(prep) % 16 == 0
    for side in ("64", "256", "264", "512"):
        block = [r for r in times if r["side"] == side]
        builds = [r for r in prep if r["side"] == side]
        assert len(block) == 12 and len(builds) == len(prep) // 4
        print(name, side, compare(block, ("ordinary", "selected"), elapsed))
        print("  preparation", compare(builds, ("fresh", "reuse"), lambda r: float(r["prep_ms"])))
    for key in ("image_error", "flux_error", "host_bytes", "device_calls"):
        print(key, max(float(r[key]) for r in times))
    print("refreshes", sum(r["refresh"] == "true" for r in times))
