"""Collect Radeon sysfs samples outside the Julia replay process."""
import csv
import os
from pathlib import Path
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "2026-12-16-radeon-residency"))
from status import sample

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
