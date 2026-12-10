"""Execute one production JWAS benchmark worker at a time with macOS resource limits."""

import argparse
import csv
from datetime import datetime
from itertools import product
from pathlib import Path
import os
import re
import shutil
import signal
import subprocess
import sys
import time

FAMILIES = ("BayesA", "BayesB", "BayesR")
ROUTES = ("dense", "packed-cpu", "packed-metal", "dense-fast", "packed-cpu-fast", "packed-metal-fast")
DEFAULT_SEEDS = (64001, 64002)
GIB = 1024**3
RESOURCE_FIELDS = (
    "peak_rss_bytes", "peak_physical_footprint_bytes", "peak_sampled_group_rss_bytes",
    "minimum_free_memory_percent", "minimum_free_disk_bytes", "process_swaps",
    "process_wall_seconds", "packed_input_bytes", "gram_cache_bytes",
)


def log(message):
    print(f"{datetime.now().isoformat(timespec='seconds')} {message}", flush=True)


def status(root, group=None):
    pressure = subprocess.check_output(["/usr/bin/memory_pressure", "-Q"], text=True)
    memory = re.search(r"memory free percentage:\s*(\d+)%", pressure)
    if memory is None:
        raise ValueError("Could not read macOS memory pressure")
    group_rss = 0
    if group is not None:
        processes = subprocess.check_output(["/bin/ps", "-axo", "pgid=,rss="], text=True)
        for line in processes.splitlines():
            if line.strip():
                pgid, rss_kib = map(int, line.split())
                if pgid == group:
                    group_rss += rss_kib * 1024
    return int(memory[1]), shutil.disk_usage(root).free, group_rss


def terminate_group(proc):
    if proc.poll() is None:
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()


def duration_and_memory(log_path):
    timed_lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
    def expect(pattern, convert):
        for line in reversed(timed_lines):
            match = re.fullmatch(pattern, line)
            if match is not None:
                return convert(match[1])
        raise ValueError(f"{log_path}: missing /usr/bin/time record for {pattern!r}")
    return {
        "process_wall_seconds": expect(r"\s*(\d+\.\d+) real\s+.*", float),
        "peak_rss_bytes": expect(r"\s*(\d+)\s+maximum resident set size\s*", int),
        "peak_physical_footprint_bytes": expect(r"\s*(\d+)\s+peak memory footprint\s*", int),
        "process_swaps": expect(r"\s*(\d+)\s+swaps\s*", int),
    }


def read_fit(path):
    with path.open(encoding="utf-8", newline="") as stream:
        records = list(csv.DictReader(stream, delimiter="\t"))
    if len(records) != 1:
        raise ValueError(f"{path}: expected one fit record")
    return records[0]


def run_one(args, family, route, seed):
    root = args.scratch
    family_dir = root / "runs" / family / route / str(seed)
    fit_metadata = family_dir / "run.tsv"
    resource_metadata = family_dir / "resources.tsv"
    if resource_metadata.is_file():
        return log(f"EXISTS {family} {route} seed={seed}")
    log_path = root / "logs" / f"{family}-{route}-{seed}.log"
    if family_dir.exists() or log_path.exists():
        raise ValueError(f"{family} {route} {seed}: unfinished paths already exist; inspect {log_path}")
    memory, disk, _ = status(root)
    min_disk = int(args.min_disk_gib * GIB)
    max_rss = int(args.max_rss_gib * GIB)
    if memory < args.start_memory_percent or disk < min_disk:
        raise RuntimeError(f"Start limit: {memory}% free memory and {disk/GIB:.1f} GiB free disk")
    if route.startswith("dense") and (root / "panel.jgb2").stat().st_size != 625_000_000:
        raise ValueError("Unexpected packed fixture size")
    command = [
        "/usr/bin/time", "-l", "/usr/bin/nice", "-n", "6", args.julia,
        f"--project={args.project}", f"--threads={args.threads}", "--startup-file=no",
        str(Path(__file__).with_name("fit.jl")), str(root), family, route,
        str(seed), str(args.passes), str(args.burnin),
    ]
    rss_max, low_memory_checks = 0, 0
    memory_min, disk_min = memory, disk
    log(f"START {family} {route} seed={seed} free_memory={memory}% disk={disk/GIB:.1f}GiB")
    with log_path.open("x") as log_stream:
        proc = subprocess.Popen(command, stdout=log_stream, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            while proc.poll() is None:
                memory, disk, rss = status(root, proc.pid)
                memory_min, disk_min, rss_max = min(memory_min, memory), min(disk_min, disk), max(rss_max, rss)
                low_memory_checks = low_memory_checks + 1 if memory < args.stop_memory_percent else 0
                if low_memory_checks >= 2 or disk < min_disk or rss > max_rss:
                    raise RuntimeError(
                        f"Resource limit: {family} {route} seed={seed}, free memory {memory}%, "
                        f"group RSS {rss/GIB:.2f} GiB, free disk {disk/GIB:.1f} GiB"
                    )
                time.sleep(3)
        finally:
            terminate_group(proc)
    if proc.returncode:
        raise RuntimeError(f"{family} {route} seed={seed} exited {proc.returncode}; see {log_path}")
    fit = read_fit(fit_metadata)
    if (fit["family"], fit["route"], fit["seed"]) != (family, route, str(seed)):
        raise ValueError(f"Run metadata does not match {family_dir}")
    resources = duration_and_memory(log_path)
    cache = root / "shared.gram"
    resources.update(
        peak_sampled_group_rss_bytes=rss_max,
        minimum_free_memory_percent=memory_min,
        minimum_free_disk_bytes=disk_min,
        packed_input_bytes=(root / "panel.jgb2").stat().st_size,
        gram_cache_bytes=cache.stat().st_size if cache.is_file() else 0,
    )
    with resource_metadata.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, RESOURCE_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerow(resources)
    if resources["peak_rss_bytes"] > max_rss:
        raise RuntimeError(f"{family} {route} seed={seed} crossed the RSS limit between samples; see {log_path}")
    log(
        f"DONE {family} {route} seed={seed} fit={float(fit['run_seconds']):.3f}s "
        f"peak_footprint={resources['peak_physical_footprint_bytes']/GIB:.2f}GiB "
        f"peak_RSS={resources['peak_rss_bytes']/GIB:.2f}GiB swaps={resources['process_swaps']} "
        f"gram={fit['gram_cache']} output={fit['output_bytes']}B"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("julia")
    parser.add_argument("project", type=Path)
    parser.add_argument("--family", action="append", choices=FAMILIES)
    parser.add_argument("--route", action="append", choices=ROUTES)
    parser.add_argument("--seed", action="append", type=int)
    parser.add_argument("--passes", default=16, type=int)
    parser.add_argument("--burnin", default=4, type=int)
    parser.add_argument("--threads", default=4, type=int)
    parser.add_argument("--min-disk-gib", default=40.0, type=float)
    parser.add_argument("--max-rss-gib", default=28.0, type=float)
    parser.add_argument("--start-memory-percent", default=43, type=int)
    parser.add_argument("--stop-memory-percent", default=20, type=int)
    args = parser.parse_args()
    args.scratch = args.scratch.resolve()
    args.project = args.project.resolve()
    if not 0 <= args.burnin < args.passes:
        parser.error("Require 0 <= burn-in < passes")
    if not 0 < args.stop_memory_percent <= args.start_memory_percent <= 100:
        parser.error("Invalid memory pressure percentages")
    if min(args.threads, args.min_disk_gib, args.max_rss_gib) <= 0:
        parser.error("Threads and resource limits must be positive")
    for name in ("panel.jgb2", "phenotypes.csv", "markers.csv", "warmup.jgb2"):
        if not (args.scratch / name).is_file():
            parser.error(f"Missing benchmark input {args.scratch / name}")
    seeds = args.seed or DEFAULT_SEEDS
    if len(set(seeds)) != len(seeds):
        parser.error("Seeds must be distinct")
    (args.scratch / "logs").mkdir(exist_ok=True)
    signal.signal(signal.SIGTERM, lambda *_: signal.raise_signal(signal.SIGINT))
    try:
        for family, route, seed in product(args.family or FAMILIES, args.route or ROUTES, seeds):
            run_one(args, family, route, seed)
    except (OSError, ValueError, RuntimeError, KeyboardInterrupt) as error:
        print(f"Benchmark stopped. {error}", file=sys.stderr)
        return 1
    log("REQUESTED FITS COMPLETE")
    return 0


if __name__ == "__main__":
    sys.exit(main())
