"""Run one production revision at a time on macOS and guard its resource use."""
import os
import pathlib
import re
import shutil
import subprocess
import sys
import time

root, project = (pathlib.Path(arg).resolve() for arg in sys.argv[1:3])
revision = sys.argv[3]
assert revision in ("original", "optimized")
script = pathlib.Path(__file__).resolve().with_name("fit.jl")
gib = 1024**3


def resources():
    pressure = subprocess.check_output(["memory_pressure", "-Q"], text=True)
    free = int(re.search(r"memory free percentage: (\d+)%", pressure).group(1))
    disk = shutil.disk_usage(root).free / gib
    scratch = int(subprocess.check_output(["du", "-sk", str(root)]).split()[0]) * 1024 / gib
    if free < 25 or disk < 10 or scratch > 3:
        raise RuntimeError(f"Budget exceeded {free=}% {disk=:.1f} GiB {scratch=:.2f} GiB")
    return free, disk, scratch


resources()
command = ["julia", "--threads=2", "--startup-file=no", "--project=" + str(project),
           str(script), str(root), revision]
env = dict(os.environ, OPENBLAS_NUM_THREADS="4", JULIA_NUM_PRECOMPILE_TASKS="2")
with (root / (revision + ".log")).open("a") as log:
    worker = subprocess.Popen(command, cwd=root, env=env, stdout=log, stderr=subprocess.STDOUT)
    try:
        ram, disk, size, rss = 100, float("inf"), 0, 0
        while worker.poll() is None:
            free, space, scratch = resources()
            ram, disk, size = min(ram, free), min(disk, space), max(size, scratch)
            proc = subprocess.run(["ps", "-o", "rss=", "-p", str(worker.pid)],
                                  capture_output=True, text=True)
            if proc.stdout.strip():
                rss = max(rss, int(proc.stdout.strip()) * 1024)
                if rss > 8 * gib:
                    raise RuntimeError(f"Worker RSS exceeded 8 GiB: {rss}")
            time.sleep(2)
    finally:
        if worker.poll() is None:
            worker.terminate()
            worker.wait()
    if worker.returncode:
        raise RuntimeError(f"Check {log.name}")
    print(f"{revision}: min free {ram}% disk {disk:.1f} GiB, "
          f"max sampled scratch {size:.3f} GiB RSS {rss / gib:.3f} GiB")
