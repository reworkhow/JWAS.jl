import json
import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd

root = Path(sys.argv[1])
marker_count = 1_000_000
expected = pd.Index((root / "panel.markerid.txt").read_text().splitlines(), dtype="str")
assert len(expected) == marker_count and expected.is_unique
assert all(identifier == f"snp{i}" for i, identifier in enumerate(expected, 1))
training_means = np.fromfile(root / "panel.mean.f32", dtype="<f4").astype("float64")
assert len(training_means) == marker_count and np.all(np.isfinite(training_means))
assert np.all((0.0 <= training_means) & (training_means <= 2.0))

marker_number = np.arange(1, marker_count + 1)
p = np.choose(marker_number % 3, (0.5, 0.125, 0.25))
offset = 2.0 * p - training_means
variance = 2.0 * p * (1.0-p)
truth = np.zeros(marker_count)
truth[:16] = float(np.float32(.18)) * np.where(marker_number[:16] % 2, 1, -1)

def weighted_product(left, right):
    return float(np.einsum("i,i,i->", variance, left, right))

def score_mean(effects):
    return float(np.einsum("i,i->", offset, effects))

def score_comparison(left, right):
    delta = left-right
    difference_mean = score_mean(delta)
    delta_variance = weighted_product(delta, delta)
    left_var = weighted_product(left, left)
    right_var = weighted_product(right, right)
    covariance = weighted_product(left, right)
    assert math.isclose(delta_variance, left_var + right_var - 2.0 * covariance,
                        rel_tol=1e-7, abs_tol=2e-14)
    return {
        "rmse": math.sqrt(delta_variance + difference_mean**2),
        "correlation": min(1.0, covariance / math.sqrt(left_var * right_var)),
        "expected_left_minus_right": difference_mean,
        "left_sd": math.sqrt(left_var),
        "right_sd": math.sqrt(right_var),
    }

alignments = {}
fits = {}
for schedule in ("ordinary", "fast"):
    for case in ("sparse", "high"):
        path = root / f"joined-{schedule}-{case}.csv.gz"
        table = pd.read_csv(path, usecols=["Marker_ID", "CPU_Estimate", "Metal_Estimate"],
                            dtype={"Marker_ID": "str"})
        normalized = table["Marker_ID"].str.strip().str.strip("'\042").str.strip()
        assert len(normalized) == marker_count and normalized.is_unique
        positions = expected.get_indexer(normalized)
        # Unique keys, exact expected count, and every lookup found establish the full join.
        assert np.all(positions >= 0) and len(np.unique(positions)) == marker_count
        assert np.all(np.isfinite(table[["CPU_Estimate", "Metal_Estimate"]].to_numpy()))
        for backend, column in (("cpu", "CPU_Estimate"), ("metal", "Metal_Estimate")):
            aligned = np.empty(marker_count)
            aligned[positions] = table[column]
            fits[schedule, case, backend] = aligned

        sample_positions = (0, 500_000, marker_count-1)
        sample = []
        for index in sample_positions:
            marker = expected[index]
            original = table.loc[normalized == marker].iloc[0]
            cpu = fits[schedule, case, "cpu"][index]
            metal = fits[schedule, case, "metal"][index]
            assert cpu == original.CPU_Estimate and metal == original.Metal_Estimate
            sample.append({"marker_id": marker, "cpu": float(cpu), "metal": float(metal)})
        alignments[f"{schedule}-{case}"] = {"matched_keys": marker_count, "sample": sample}

result = {"alignments": alignments, "same_schedule": {}, "cross_schedule": {}, "truth": {}}
for schedule in ("ordinary", "fast"):
    for case in ("sparse", "high"):
        left = fits[schedule, case, "cpu"]
        right = fits[schedule, case, "metal"]
        result["same_schedule"][f"{schedule}-{case}"] = score_comparison(left, right)
        for backend, effects in (("cpu", left), ("metal", right)):
            result["truth"][f"{schedule}-{case}-{backend}"] = score_comparison(effects, truth)

for case in ("sparse", "high"):
    for backend in ("cpu", "metal"):
        result["cross_schedule"][f"{case}-{backend}"] = score_comparison(
            fits["ordinary", case, backend], fits["fast", case, backend]
        )

print(json.dumps(result, indent=2))
