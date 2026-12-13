"""Run the six matched BayesC routes with bounded Mac Studio resources."""
import argparse
from collections import deque
from datetime import datetime
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import time


GIB = 2**30
LANES = {
    "packed_cpu": (4, ("packed-cpu", "packed-cpu-fast"), 1),
    "metal": (1, ("packed-metal", "packed-metal-fast"), 4),
    "dense": (1, ("dense", "dense-fast"), 4),
}


def log(message):
    print(f"{datetime.now().isoformat(timespec='seconds')} {message}", flush=True)


def request_stop(_signum, _frame):
    raise KeyboardInterrupt


def memory_available():
    output = subprocess.check_output(["/usr/bin/memory_pressure", "-Q"], text=True)
    return int(re.search(r"memory free percentage: (\d+)%", output).group(1))


def owned_footprint(roots):
    rows = subprocess.check_output(["/bin/ps", "-axo", "pid=,ppid=,rss="], text=True)
    processes = [tuple(map(int, line.split())) for line in rows.splitlines() if line.strip()]
    descendants = set(roots)
    while True:
        child_ids = {pid for pid, parent, _ in processes if parent in descendants}
        if child_ids <= descendants:
            break
        descendants.update(child_ids)
    return 1024 * sum(rss for pid, _, rss in processes if pid in descendants)


def marker_file(folder):
    return folder / "MCMC_samples_marker_effects_geno_y.txt"


def complete(folder):
    return (folder / "run.tsv").is_file() and marker_file(folder).with_suffix(".txt.gz").is_file()


def schedule(root, julia, project):
    queues = {
        lane: deque((method, chain) for method in methods for chain in range(1, 5))
        for lane, (_, methods, _) in LANES.items()
    }
    active = {}
    failures = []
    last_checkpoint = 0.0
    low_memory_checks = 0
    try:
        while active or any(queues.values()):
            for pid, (proc, lane, method, chain, stream) in list(active.items()):
                status = proc.poll()
                if status is None:
                    continue
                del active[pid]
                stream.close()
                folder = root / "runs" / "fixed" / method / str(chain)
                if status == 0:
                    result = subprocess.run(["/usr/bin/gzip", "-1", str(marker_file(folder))])
                    status = result.returncode
                if status == 0 and complete(folder):
                    log(f"DONE {method} {chain}")
                else:
                    log(f"FAILED {method} {chain} exit={status}")
                    failures.append((method, chain))

            free_percent = memory_available()
            disk_free = shutil.disk_usage(root).free
            rss = owned_footprint(active)
            low_memory_checks = low_memory_checks + 1 if free_percent < 20 else 0
            if low_memory_checks >= 2 or disk_free < 35 * GIB or rss > 24 * GIB:
                raise RuntimeError(
                    f"Resource limit reached (system free {free_percent}%, "
                    f"owned RSS {rss/GIB:.1f} GiB, disk {disk_free/GIB:.1f} GiB)"
                )
            if time.monotonic() - last_checkpoint >= 30:
                log(f"RESOURCES active={len(active)} available={free_percent}% "
                    f"rss_gib={rss/GIB:.2f} disk_free_gib={disk_free/GIB:.1f}")
                last_checkpoint = time.monotonic()

            if free_percent >= 43 and disk_free >= 40 * GIB:
                for lane, queue in queues.items():
                    limit, _, threads = LANES[lane]
                    slots = limit - sum(job[1] == lane for job in active.values())
                    for _ in range(slots):
                        if not queue:
                            break
                        method, chain = queue.popleft()
                        folder = root / "runs" / "fixed" / method / str(chain)
                        if complete(folder):
                            log(f"EXISTS {method} {chain}")
                            continue
                        if folder.exists():
                            log(f"INCOMPLETE {method} {chain} in {folder}")
                            failures.append((method, chain))
                            continue
                        stream = (root / "logs" / f"{method}-{chain}.log").open("x")
                        args = [
                            "/usr/bin/time", "-l", "/usr/bin/nice", "-n", "8", julia,
                            f"--project={project}", f"--threads={threads}", "--startup-file=no",
                            str(root / "fit.jl"), str(root), method, str(chain),
                        ]
                        proc = subprocess.Popen(args, stdout=stream, stderr=subprocess.STDOUT,
                                                start_new_session=True)
                        active[proc.pid] = (proc, lane, method, chain, stream)
                        log(f"START {method} {chain} pid={proc.pid}")
            elif not active and any(queues.values()):
                raise RuntimeError(f"Start guard blocked at {free_percent}% free RAM and {disk_free/GIB:.1f} GiB disk")
            if active or any(queues.values()):
                time.sleep(5)
    finally:
        for proc, _, _, _, stream in active.values():
            if proc.poll() is None:
                try:
                    os.killpg(proc.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
            stream.close()
    if failures:
        raise SystemExit(f"Failed chains: {failures}")
    log("ALL_CHAINS_COMPLETE")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("julia")
    parser.add_argument("project")
    args = parser.parse_args()
    signal.signal(signal.SIGTERM, request_stop)
    schedule(args.root.resolve(), args.julia, args.project)
