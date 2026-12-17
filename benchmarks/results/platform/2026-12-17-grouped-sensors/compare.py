"""Compile in parallel, then let one prepared backend at a time collect samples."""
import os
from pathlib import Path
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
source = here.parent / "2026-12-16-radeon-queues" / "replay.jl"
cases = os.getenv("CASES", "classic,copper,gpi2,spiders,cal2-scc,cal2-scc_unfringed,cal2-llowfs")
root, apps = map(Path, sys.argv[1:3])
processes = {}


def wait_for(message):
    while True:
        waiting = False
        for name, proc in processes.items():
            lines = (root / name / "run.log").read_text(errors="replace").splitlines()
            if proc.poll() is not None:
                raise RuntimeError(f"{name} exited before {message}, check {root/name/'run.log'}")
            waiting |= message not in lines
        if not waiting:
            return
        time.sleep(0.25)


try:
    for backend, env in zip(("cpu", "cuda", "amdgpu"), sys.argv[3:], strict=True):
        folder = root / backend
        folder.mkdir(parents=True, exist_ok=True)
        with (folder / "run.log").open("w") as log:
            processes[backend] = subprocess.Popen(
                ["julia", "--startup-file=no", "--compiled-modules=existing",
                 f"--project={env}", source, backend, apps, folder],
                stdin=subprocess.PIPE, stdout=log, stderr=subprocess.STDOUT,
                env=dict(os.environ, COORDINATED="1", CASES=cases, SAVE_PRODUCTS="1"))
    for label in cases.split(","):
        wait_for(f"READY {label}")
        for name, proc in processes.items():
            print(f"Timing {name} {label}", flush=True)
            proc.stdin.write(b"run\n")
            proc.stdin.flush()
            while f"DONE {label}" not in (root / name / "run.log").read_text().splitlines():
                if proc.poll() is not None:
                    raise RuntimeError(f"{name} exited during {label}")
                time.sleep(0.1)
        for proc in processes.values():
            proc.stdin.write(b"next\n")
            proc.stdin.flush()
    for name, proc in processes.items():
        if proc.wait():
            raise RuntimeError(f"{name} failed final checks")
finally:
    for proc in processes.values():
        if proc.poll() is None:
            proc.terminate()
            proc.wait()
