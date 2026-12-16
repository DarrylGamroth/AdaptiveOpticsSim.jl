"""Time Julia from process launch through the synchronized first frame."""

import subprocess
import sys
import time

start = time.monotonic_ns()
with subprocess.Popen(sys.argv[1:], stdout=subprocess.PIPE, text=True) as process:
    for line in process.stdout:
        if line.startswith("1,frame,"):
            print("startup_ms,", (time.monotonic_ns() - start) / 1e6, sep="")
        print(line, end="", flush=True)
    sys.exit(process.wait())
