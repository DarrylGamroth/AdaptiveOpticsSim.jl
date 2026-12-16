"""Run captured graph pairs with the same host sampling as the queue controls."""
import os
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1] / "2026-12-16-radeon-queues"))
from worker import record

project, out, *roots = sys.argv[1:]
out = Path(out)
out.mkdir(parents=True, exist_ok=False)
env = os.environ.copy()
env.pop("GPU_MAX_HW_QUEUES", None)
command = ["taskset", "-c", "2,4,6,8", "julia", "--startup-file=no",
           "--compiled-modules=existing", f"--project={project}", here / "replay.jl",
           out, *roots]
record(command, out, env)
