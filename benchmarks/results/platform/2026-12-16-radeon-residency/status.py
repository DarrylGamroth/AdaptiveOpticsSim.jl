"""Read the AMD device and KFD sysfs counters during a run."""
import sys
from pathlib import Path
from time import monotonic, sleep

dev = Path("/sys/class/drm/card0/device")
assert (dev / "vendor").read_text().strip() == "0x1002"
hw = next((dev / "hwmon").glob("hwmon*"))
kfd = Path("/sys/class/kfd/kfd/proc")


def read(path):
    return int(path.read_text().strip())


def queues():
    entries = []
    for p in sorted(kfd.iterdir()):
        kinds = [read(q / "type") for q in (p / "queues").iterdir()]
        entries.append(f"{p.name}:{kinds.count(0)}:{len(kinds)-kinds.count(0)}")
    return ";".join(entries)


def sample():
    return (read(dev / "gpu_busy_percent"), read(hw / "freq1_input"),
            read(hw / "temp1_input"), read(hw / "power1_input"),
            read(dev / "mem_info_gtt_used"), read(dev / "mem_info_vram_used"),
            sum(map(read, kfd.glob("*/stats_*/evicted_ms"))), queues())


if __name__ == "__main__":
    start = monotonic()
    while True:
        try:
            print(*sample(), sep=",", flush=True)
        except FileNotFoundError:
            pass
        if len(sys.argv) == 1 or monotonic() - start > float(sys.argv[1]):
            break
        sleep(0.05)
