"""Collect Radeon sysfs samples outside the Julia replay process."""
import csv
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "2026-12-16-radeon-residency"))


def telemetry(samples, start, end):
    active = [row for row in samples if start <= int(row[1]) <= end]
    assert active, (start, end)
    queues = set()
    for row in active:
        pid, *_ = row
        owners = [q.split(":") for q in row[-1].split(";")]
        assert len(owners) == 1 and owners[0][0] == pid, owners
        queues.add(int(owners[0][1]))
    assert len(queues) == 1 and min(queues) > 0, queues
    return (queues.pop(), len(active), median(int(x[3]) for x in active) / 1e6,
            median(int(x[4]) for x in active) / 1000,
            max(int(x[6]) for x in active), max(int(x[7]) for x in active),
            int(active[-1][8]) - int(active[0][8]))


def record(command, out, env):
    from status import sample

    with (out / "status.csv").open("a") as status:
        rows = csv.writer(status, lineterminator="\n")
        with subprocess.Popen(command, env=env) as job:
            while job.poll() is None:
                try:
                    rows.writerow((job.pid, time.monotonic_ns(), *sample()))
                    status.flush()
                except FileNotFoundError:
                    pass
                time.sleep(0.05)
            sys.exit(job.returncode)


if __name__ == "__main__":
    project, apps, root, mode, *cases = sys.argv[1:]
    out = Path(root) / mode
    out.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env.pop("GPU_MAX_HW_QUEUES", None)
    if mode == "capped":
        env["GPU_MAX_HW_QUEUES"] = "2"
    elif mode != "default":
        raise ValueError(mode)
    env["CASES"] = ",".join(cases or ["classic", "copper", "gpi2", "spiders",
                                      "cal2-scc", "cal2-scc_unfringed", "cal2-llowfs"])
    command = ["taskset", "-c", "2,4,6,8", "julia", "--startup-file=no",
               "--compiled-modules=existing", f"--project={project}",
               here / "replay.jl", "amdgpu", apps, out]
    record(command, out, env)
