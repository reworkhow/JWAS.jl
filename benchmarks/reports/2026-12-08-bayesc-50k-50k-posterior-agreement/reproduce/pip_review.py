"""Review the largest Monte Carlo PIP gaps and threshold crossings."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from compare import METHODS, diagnostics, mean_difference, normalize_id, open_marker_draws


def run(root, label):
    report = json.loads((root / f"posterior_comparisons_{label}.json").read_text())["scenarios"]["fixed"]
    worst = report["worst_all_marker_pip_difference"]
    probe_ids = {worst["max_abs_marker_id"]}
    crossings = {}
    with (root / f"joined_markers_{label}.csv").open() as data:
        markers = {}
        for row in csv.DictReader(data):
            key = normalize_id(row["Marker_ID"])
            if key in markers:
                raise ValueError(f"Duplicate marker key {key}")
            markers[key] = [float(row[f"{method}_Model_Frequency"]) for method in METHODS]
    if len(markers) != 50_000:
        raise ValueError("Expected 50,000 joined markers")
    for cutoff in (0.50, 0.90, 0.99):
        ids = [key for key, values in markers.items() if min(values) < cutoff <= max(values)]
        crossings[str(cutoff)] = ids
        probe_ids.update(ids)
    probe_ids = sorted(probe_ids)
    stats = {}
    for index, method in enumerate(METHODS):
        chains = []
        chain_ids = tuple(row["chain"] for row in report["methods"][method]["run_metadata"])
        for chain in chain_ids:
            directory = root / "runs" / "fixed" / method / chain
            _, stream = open_marker_draws(directory)
            with stream:
                ids = [normalize_id(x) for x in next(csv.reader([stream.readline()]))]
                if len(ids) != len(markers) or set(ids) != markers.keys():
                    raise ValueError(f"Marker keys do not match panel in {directory}")
                positions = {key: i for i, key in enumerate(ids)}
                draws = np.loadtxt(stream, delimiter=",", usecols=tuple(positions[key] for key in probe_ids),
                                   ndmin=2)
            if draws.shape != (260, len(probe_ids)):
                raise ValueError(f"Invalid probe draws in {directory}")
            chains.append(draws != 0)
        draws = np.stack(chains)
        stats[method] = {}
        for k, key in enumerate(probe_ids):
            desc = diagnostics(draws[:, :, k].astype(float))
            if abs(desc["mean"] - markers[key][index]) > 1e-12:
                raise ValueError(f"Joined PIP disagreement at {method} {key}")
            stats[method][key] = desc
    result = dict(selected_after_comparison=True, cutoff_disagreements=crossings,
                  diagnostics_by_method=stats, largest_gap=worst)
    key = worst["max_abs_marker_id"]
    result["largest_gap"]["difference_diagnostic"] = mean_difference(
        stats[worst["left"]][key], stats[worst["right"]][key]
    )
    filename = "pip_review.json" if label == "fixed" else f"pip_review_{label}.json"
    (root / filename).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    run(args.root, "fixed_extended" if args.extended else "fixed")
