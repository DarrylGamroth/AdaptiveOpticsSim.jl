"""Run both revisions on the same host. Only the selected process replays a graph."""
from pathlib import Path
from subprocess import PIPE, Popen, STDOUT
import sys

root, apps = map(Path, sys.argv[1:3])
driver = Path(__file__).with_name("run.jl")
jobs = {}

def ready(name, graph, block):
    process = jobs[name]
    with (root / (name + ".log")).open("a") as log:
        for line in process.stdout:
            log.write(line)
            if line.strip() == f"READY {graph} {block}":
                return
    raise RuntimeError(f"{name} exited before {graph} block {block}")

def release(name):
    print("Running", name, flush=True)
    jobs[name].stdin.write("run\n")
    jobs[name].stdin.flush()

try:
    for device in sys.argv[3:]:
        for version in ("before", "after"):
            name = device + "-" + version
            env = root / (name if version == "before" else device)
            command = ["julia", "--startup-file=no", "--compiled-modules=existing",
                       f"--project={env}", str(driver), device, str(apps), str(root / name)]
            jobs[name] = Popen(command, stdin=PIPE, stdout=PIPE, stderr=STDOUT, text=True)
    for graph in ("gpi2", "spiders"):
        for name in jobs:
            ready(name, graph, 1)
        for block in range(1, 7):
            for name in (jobs if block % 2 else reversed(jobs)):
                release(name)
                ready(name, graph, block + 1)
        for name in jobs:
            release(name)
    for name, job in jobs.items():
        with (root / (name + ".log")).open("a") as log:
            log.write(job.stdout.read())
        assert job.wait() == 0, name
finally:
    for job in jobs.values():
        if job.poll() is None:
            job.stdin.close()
            job.terminate()
            job.wait()
