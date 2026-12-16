"""Replay the original paired worker with one idle HIP peer on the Radeon."""
import csv
import subprocess as sp
import sys
from pathlib import Path

from status import sample

root, apps = map(Path, sys.argv[1:])
previous = Path(__file__).resolve().parent.parent / "2026-12-16-splitmix-graphs"
driver = previous / "run.jl"
stem = root / "confirm"


def send(job, command):
    print(command, file=job.stdin, flush=True)


def wait_for(job, token):
    for line in job.stdout:
        print(line, end="", flush=True)
        if line.strip() == token:
            return
    raise RuntimeError(f"Missing {token}")


def replay(job, label, output):
    wait_for(job, f"READY {label} 1")
    for count in (0, 4, 2):
        with sp.Popen([root / "peer"], text=True, stdout=sp.PIPE, stdin=sp.PIPE) as peer:
            wait_for(peer, "READY")
            if count:
                send(peer, f"streams {count}")
                wait_for(peer, "READY")
            for _ in range(2):
                output.writerow((label, count, "before", *sample()))
                send(job, "run")
                for line in job.stdout:
                    print(line, end="", flush=True)
                    if line.startswith("READY "):
                        break
                else:
                    raise RuntimeError("Worker exited early")
                output.writerow((label, count, "after", *sample()))
            send(peer, "exit")
            assert peer.wait() == 0
    send(job, "run")


command = ["julia", "--startup-file=no", "--compiled-modules=existing",
           f"--project={root / 'env'}", driver, "amdgpu", apps, stem]
with (root / "confirm-status.csv").open("w") as log:
    rows = csv.writer(log, lineterminator="\n")
    rows.writerow(("graph", "streams", "when", "busy", "hz", "mC", "uW",
                   "gtt", "vram", "evicted_ms", "queues"))
    with sp.Popen(command, text=True, stdin=sp.PIPE, stdout=sp.PIPE) as job:
        for graph in ("gpi2", "spiders"):
            replay(job, graph, rows)
            log.flush()
        assert job.wait() == 0
assert (root / "confirm-checks.csv").read_bytes() == (
    previous / "isolated/amdgpu-after-checks.csv").read_bytes()
