"""Compare matched Gaussian marker effects and held-out genetic scores by key."""

import argparse
import csv
from itertools import combinations
import json
from pathlib import Path
import re
import sys

import numpy as np

from run import DEFAULT_SEEDS, FAMILIES, ROUTES, previous_module, read_fit


base = previous_module("compare")
VARIANCE_FIELDS = ("residual_variance_draw_mean", "marker_variance_draw_mean")
WORKSPACE_SETUP = re.compile(r"Packed (?:CPU|Metal) workspace setup completed in ([0-9.]+) seconds\.")


def scalar_checks(folder, family, retained, marker_count):
    checks = read_fit(folder / "model_checks.tsv")
    for key in ("marker_variance", "residual_variance", "marker_variance_prior_scale", "implied_genomic_variance"):
        checks[key] = float(checks[key])
        if not np.isfinite(checks[key]) or checks[key] <= 0:
            raise ValueError(f"{folder}: invalid final {key}")
    expected_scales = marker_count if family == "BayesL" else 0
    checks["local_scale_count"] = int(checks["local_scale_count"])
    if checks["local_scale_count"] != expected_scales:
        raise ValueError(f"{folder}: wrong number of final marker-local scales")
    scale_fields = ("local_scale_min", "local_scale_mean", "local_scale_max")
    if expected_scales:
        scales = [float(checks[key]) for key in scale_fields]
        if not np.isfinite(scales).all() or not 0 < scales[0] <= scales[1] <= scales[2]:
            raise ValueError(f"{folder}: invalid BayesL marker-local scales")
        checks.update(zip(scale_fields, scales))
    else:
        if any(checks[key] for key in scale_fields):
            raise ValueError(f"{folder}: unexpected RR-BLUP marker-local scales")
        checks.update(dict.fromkeys(scale_fields))
    for name, filename, skiprows in (
        ("residual", "MCMC_samples_residual_variance.txt", 1),
        ("marker", "MCMC_samples_marker_effects_variances_geno.txt", 0),
    ):
        values = np.loadtxt(folder / filename, delimiter=",", skiprows=skiprows, ndmin=2)
        if values.shape != (retained, 1) or not np.isfinite(values).all() or np.any(values <= 0):
            raise ValueError(f"{folder}: invalid {name} variance samples, shape={values.shape}")
        if retained > 1 and np.ptp(values) == 0:
            raise ValueError(f"{folder}: sampled {name} variance did not change")
        if not np.isclose(values[-1, 0], checks[f"{name}_variance"], rtol=1e-6, atol=0):
            raise ValueError(f"{folder}: final and last saved {name} variance disagree")
        checks[f"{name}_variance_draw_mean"] = float(values.mean())
    pi = (folder / "MCMC_samples_pi_geno.txt").read_text().splitlines()
    if len(pi) != retained or any(value.strip().lower() not in {"false", "0", "0.0"} for value in pi):
        raise ValueError(f"{folder}: expected fixed zero exclusion probability")
    return checks


def compare_fits(left, right, arrays, scores, checks, keys, causal, holdout_ids):
    return {
        **base.compare_arrays(arrays[left][:, :2], arrays[right][:, :2], keys, causal, base.FIELDS[:2]),
        "heldout_scores": base.differences(scores[left], scores[right], holdout_ids),
        "variance_mean_differences": {name: checks[left][name] - checks[right][name] for name in VARIANCE_FIELDS},
    }


def analyze(root, seeds, passes, burnin):
    keys, truth, causal = base.read_truth(root / "markers.csv")
    positions = {key: i for i, key in enumerate(keys)}
    holdout_ids, holdout_truth, holdout_genotypes = base.read_holdout(root, truth)
    results, measurements = {}, []
    for family in FAMILIES:
        for schedule, backends in (("ordinary", ROUTES[:3]), ("fast", ROUTES[3:])):
            label = f"{family}_{schedule}"
            arrays, scores, checks = {}, {}, {}
            for route in backends:
                for seed in seeds:
                    key = (route, seed)
                    path = root / "runs" / family / route / str(seed)
                    measurement = base.fit_info(path, family, route, seed, passes, burnin)
                    log_path = root / "logs" / f"{family}-{route}-{seed}.log"
                    setup = WORKSPACE_SETUP.findall(log_path.read_text(errors="replace")) if log_path.is_file() else []
                    measurement["target_packed_workspace_setup_seconds"] = float(setup[-1]) if setup else None
                    measurements.append(measurement)
                    values = base.read_summary(path / "marker_effects_geno.txt", keys, positions, base.FIELDS)
                    if not np.array_equal(values[:, 2], np.ones(len(keys))):
                        raise ValueError(f"{path}: expected all SNPs to be included by construction")
                    arrays[key] = values
                    scores[key] = base.genetic_scores(holdout_genotypes, values[:, 0])
                    checks[key] = {
                        "planted_signs_recovered": int(np.sum(values[causal, 0] * truth[causal] > 0)),
                        "heldout_against_truth": base.differences(scores[key], holdout_truth, holdout_ids),
                        "heldout_score_variance": float(np.var(scores[key], ddof=1)),
                        **scalar_checks(path, family, passes - burnin, len(keys)),
                    }
            sample = {}
            for i in (0, 15, len(keys) // 2, len(keys) - 1):
                sample[keys[i]] = {
                    f"{route}:{seed}": dict(zip(base.FIELDS, values[i].tolist()))
                    for (route, seed), values in arrays.items()
                }
                print(f"{label} joined {keys[i]} " + ", ".join(
                    f"{route}:{seed}={values[i, 0]:+.4g}" for (route, seed), values in arrays.items()
                ))
            same_seed = [
                {
                    "left": left, "right": right, "seed": seed,
                    **compare_fits((left, seed), (right, seed), arrays, scores, checks, keys, causal, holdout_ids),
                }
                for left, right in combinations(backends, 2) for seed in seeds
            ]
            between_seeds = [
                {
                    "route": route, "left_seed": left, "right_seed": right,
                    **compare_fits((route, left), (route, right), arrays, scores, checks, keys, causal, holdout_ids),
                }
                for route in backends for left, right in combinations(seeds, 2)
            ]
            base.write_join(root, label, keys, truth, base.FIELDS, arrays)
            with (root / f"joined_holdout_{label}.csv").open("w", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(["ID", "Truth", *(f"{route}_{seed}" for route, seed in scores)])
                for i, individual in enumerate(holdout_ids):
                    writer.writerow([individual, holdout_truth[i], *(values[i] for values in scores.values())])
            results[label] = {
                "aligned_marker_count": len(keys), "aligned_holdout_count": len(holdout_ids),
                "aligned_marker_sample": sample,
                "fit_checks": {route: {str(seed): checks[route, seed] for seed in seeds} for route in backends},
                "same_seed_comparisons": same_seed, "between_seed_reference": between_seeds,
            }
    return results, measurements


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--passes", default=16, type=int)
    parser.add_argument("--burnin", default=4, type=int)
    parser.add_argument("--seed", action="append", type=int)
    args = parser.parse_args()
    seeds = tuple(args.seed or DEFAULT_SEEDS)
    if len(seeds) < 2 or len(set(seeds)) != len(seeds):
        parser.error("Specify at least two distinct seeds")
    if not 0 <= args.burnin < args.passes:
        parser.error("Require 0 <= burn-in < passes")
    try:
        metrics, measurements = analyze(args.scratch, seeds, args.passes, args.burnin)
        report = {
            "seeds": seeds, "passes": args.passes, "burnin": args.burnin,
            "summary_draws_per_fit": args.passes - args.burnin, "estimates_pip": False,
            "comparison_scope": "Same prior family and schedule. All SNPs are included in both models by construction.",
            "comparisons": metrics,
        }
        (args.scratch / "comparisons.json").write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        with (args.scratch / "measurements.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, measurements[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(measurements)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
        print(f"Comparison failed. {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
