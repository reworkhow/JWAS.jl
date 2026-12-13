import csv
from pathlib import Path
import re
import statistics
import sys

root = Path(sys.argv[1])
partial = "--partial" in sys.argv[2:]
rows = []
for path in sorted((root / "logs").glob("*.log")):
    method, sep, scenario = path.stem.rpartition("-")
    if not sep or scenario not in ("sparse", "high"):
        continue
    content = path.read_text()
    if partial and "peak memory footprint" not in content:
        continue
    parsed = []
    for line in content.splitlines():
        seconds, sep, message = line.partition("\t")
        if not sep:
            raise ValueError(f"Missing timestamp in {path.name}: {line!r}")
        parsed.append((float(seconds), message))
    position = next(i for i, (_, msg) in enumerate(parsed) if msg.startswith("RUN_START target "))
    messages = parsed[position:]
    metadata = dict(field.split("=", 1) for field in messages[0][1].split()[2:])
    raw = next(msg for _, msg in messages if msg.startswith("BENCHMARK target "))
    metrics = dict(field.split("=", 1) for field in raw.split()[2:])
    points = [(int(msg.split(": ")[1]), elapsed) for elapsed, msg in messages
              if re.match(r"^Posterior means at iteration: \d+\s*$", msg)]
    assert [i for i, _ in points] == list(range(1, int(metadata["passes"]) + 1)), path.name
    intervals = [end[1] - start[1] for start, end in zip(points, points[1:])]
    assert len(intervals) >= 3 and min(intervals) > 0, (path.name, intervals)
    setup = next((float(match.group(1)) for _, msg in messages
                  if (match := re.fullmatch(r"Packed (?:CPU|Metal) workspace setup completed in ([\d.]+) seconds.", msg))),
                 None)
    peak_rss = next(int(msg.split()[0]) for _, msg in messages if msg.endswith("maximum resident set size"))
    peak_footprint = next(int(msg.split()[0]) for _, msg in messages if msg.endswith("peak memory footprint"))
    marker_count = int(metadata["p"])
    seconds_per_pass = statistics.mean(intervals)
    target_passes = 448 if method.endswith("-fast") else 5000
    projected_hours = seconds_per_pass * target_passes * 1_000_000 / marker_count / 3600
    rows.append(
        dict(method=method, scenario=scenario, individuals=metadata["n"], markers=marker_count,
             seed=metadata["seed"], pi=metadata["pi"], chain_length=metadata["chain_length"],
             measured_passes=metadata["passes"], rate_intervals=len(intervals),
             seconds_per_measured_pass=f"{seconds_per_pass:.6f}",
             min_interval_seconds=f"{min(intervals):.6f}",
             max_interval_seconds=f"{max(intervals):.6f}",
             first_pass_with_setup_seconds=f"{points[0][1] - messages[0][0]:.6f}",
             input_seconds=metrics["load_seconds"], run_seconds=metrics["run_seconds"],
             packed_workspace_setup_seconds=setup, cache_preexisted=metadata["cache_exists"],
             peak_physical_footprint_bytes=peak_footprint, peak_rss_bytes=peak_rss,
             peak_metal_allocator_bytes=metrics["gpu_peak_bytes"], metal_samples=metrics["gpu_samples"],
             output_bytes=metrics["output_bytes"], mean_active=metrics["mean_active"],
             projected_target_passes=target_passes, projected_sampling_hours=f"{projected_hours:.6f}")
    )

if not partial:
    assert len(rows) == 12, f"Expected six methods × two scenarios, got {len(rows)}"
with (root / "measurements.csv").open("w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
for row in rows:
    print(row["method"], row["scenario"], row["seconds_per_measured_pass"],
          row["run_seconds"], row["packed_workspace_setup_seconds"],
          f'{row["peak_physical_footprint_bytes"] / 2**30:.3f} GiB footprint',
          row["projected_sampling_hours"] + " h projected")
