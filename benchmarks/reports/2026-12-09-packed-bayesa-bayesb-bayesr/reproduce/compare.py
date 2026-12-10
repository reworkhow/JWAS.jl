"""Check complete keyed JWAS benchmark summaries and export same-schedule comparisons."""

import argparse
import csv
import gzip
from itertools import combinations
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

from run import DEFAULT_SEEDS, FAMILIES, ROUTES, read_fit

FIELDS = ("Estimate", "SD", "Model_Frequency")
CLASS_FIELDS = ("Class1_Frequency", "Class2_Frequency", "Class3_Frequency",
                "Class4_Frequency", "MediumLarge_Frequency")
MARKER_COUNT = 50_000
HOLDOUT_COUNT = 512
NUMERIC_ID = re.compile(r"[+-]?\d+(?:\.0+)?")


def normalize(raw):
    value = raw.strip().strip("\"'").strip()
    if not value:
        raise ValueError("Empty marker ID")
    return str(int(value.split(".", 1)[0])) if NUMERIC_ID.fullmatch(value) else value


def check_header(reader, required, path):
    if any((reader.fieldnames or []).count(key) != 1 for key in required):
        raise ValueError(f"{path}: required columns must be present and unique: {required}")


def read_truth(path):
    markers, truth, seen = [], [], set()
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        check_header(reader, ("Marker_ID", "Truth"), path)
        for record in reader:
            key = normalize(record["Marker_ID"])
            if key in seen:
                raise ValueError(f"{path}: duplicate normalized marker ID {key}")
            markers.append(key)
            seen.add(key)
            truth.append(float(record["Truth"]))
    truth = np.asarray(truth)
    if len(markers) != MARKER_COUNT or not np.isfinite(truth).all():
        raise ValueError(f"{path}: expected {MARKER_COUNT} unique markers and finite truth")
    causal = np.flatnonzero(truth)
    if not np.array_equal(causal, np.arange(16)):
        raise ValueError(f"{path}: expected the first 16 markers to be planted effects")
    return markers, truth, causal


def read_summary(path, keys, positions, fields):
    values = np.empty((len(keys), len(fields)), dtype=float)
    assigned = np.zeros(len(keys), dtype=bool)
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        check_header(reader, ("Marker_ID", *fields), path)
        for record in reader:
            key = normalize(record["Marker_ID"])
            index = positions.get(key)
            if index is None or assigned[index]:
                raise ValueError(f"{path}: extra or duplicate normalized marker ID {key}")
            assigned[index] = True
            values[index] = [float(record[field]) for field in fields]
    if not assigned.all():
        index = int(np.flatnonzero(~assigned)[0])
        raise ValueError(f"{path}: missing {int((~assigned).sum())} markers, starting with {keys[index]}")
    if not np.isfinite(values).all() or np.any(values[:, 1] < 0):
        raise ValueError(f"{path}: nonfinite results or negative posterior SD")
    if np.any((values[:, 2:] < -1e-6) | (values[:, 2:] > 1 + 1e-6)):
        raise ValueError(f"{path}: invalid posterior frequency")
    if fields != FIELDS and not (
        np.allclose(values[:, 3:7].sum(axis=1), 1, rtol=0, atol=1e-6)
        and np.allclose(values[:, 4:7].sum(axis=1), values[:, 2], rtol=0, atol=1e-6)
        and np.allclose(values[:, 5:7].sum(axis=1), values[:, 7], rtol=0, atol=1e-6)
    ):
        raise ValueError(f"{path}: BayesR class frequencies disagree with inclusion frequencies")
    return values


def genetic_scores(genotypes, effects):
    return np.einsum("ij,j->i", genotypes, effects, dtype=np.float64)


def read_holdout(root, marker_truth):
    path = root / "holdout.csv"
    ids, truth, seen = [], [], set()
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        check_header(reader, ("ID", "Truth"), path)
        for record in reader:
            key = normalize(record["ID"])
            if key in seen:
                raise ValueError(f"{path}: duplicate normalized holdout ID {key}")
            ids.append(key)
            seen.add(key)
            truth.append(float(record["Truth"]))
    truth = np.asarray(truth)
    if len(ids) != HOLDOUT_COUNT or not np.isfinite(truth).all():
        raise ValueError(f"{path}: expected {HOLDOUT_COUNT} unique IDs and finite truth")
    design_path = root / "holdout.f32"
    if design_path.stat().st_size != HOLDOUT_COUNT * len(marker_truth) * 4:
        raise ValueError(f"{design_path}: wrong packed holdout dimensions")
    genotypes = np.memmap(design_path, mode="r", dtype="<f4", shape=(HOLDOUT_COUNT, len(marker_truth)))
    if not np.isfinite(genotypes).all():
        raise ValueError(f"{design_path}: nonfinite centered genotypes")
    if not np.allclose(genetic_scores(genotypes, marker_truth), truth, rtol=1e-5, atol=5e-6):
        raise ValueError(f"{design_path}: keyed individual and marker order disagrees with the score truth")
    return ids, truth, genotypes


def differences(a, b, ids):
    delta = a - b
    absolute = np.abs(delta)
    max_index = int(np.argmax(absolute))
    return {
        "pearson_r": (float(np.corrcoef(a, b)[0, 1]) if np.ptp(a) and np.ptp(b) else None),
        "max_abs": float(absolute[max_index]),
        "max_abs_marker_id": ids[max_index],
        "left_at_max": float(a[max_index]),
        "right_at_max": float(b[max_index]),
        "rmse": float(np.sqrt(np.mean(delta ** 2))),
        "exact_equal": int(np.count_nonzero(delta == 0)),
    }


def compare_arrays(left, right, ids, causal, fields):
    causal_ids = [ids[index] for index in causal]
    return {
        "all_markers": {
            field: differences(left[:, j], right[:, j], ids) for j, field in enumerate(fields)
        },
        "planted_effects": {
            field: differences(left[causal, j], right[causal, j], causal_ids) for j, field in enumerate(fields)
        },
    }


def fit_info(path, family, route, seed, passes, burnin):
    fit = read_fit(path / "run.tsv")
    resources = read_fit(path / "resources.tsv")
    if (fit["family"], fit["route"], int(fit["seed"])) != (family, route, seed):
        raise ValueError(f"{path}: wrong family, route, or seed metadata")
    counts = tuple(int(fit[k]) for k in ("n", "p", "passes", "burnin"))
    if counts != (50_000, MARKER_COUNT, passes, burnin):
        raise ValueError(f"{path}: inconsistent dimensions or sampling metadata {counts}")
    width = math.isqrt(counts[0]) if route.endswith("-fast") else 1
    if int(fit["block_width"]) != width or int(fit["chain_length"]) != width * passes:
        raise ValueError(f"{path}: inconsistent block scheduling metadata")
    converted = dict(fit, **resources)
    converted["marker_variance_trace_bytes"] = (path / "MCMC_samples_marker_effects_variances_geno.txt").stat().st_size
    converted["marker_summary_bytes"] = (path / "marker_effects_geno.txt").stat().st_size
    for key, value in converted.items():
        if key in ("family", "route", "gram_cache"):
            continue
        converted[key] = float(value) if key.endswith("_seconds") else int(value)
        if not math.isfinite(converted[key]) or converted[key] < 0:
            raise ValueError(f"{path}: invalid value for {key}")
    return converted


def check_scalar_draws(folder, family, retained):
    residual = np.loadtxt(folder / "MCMC_samples_residual_variance.txt", delimiter=",", skiprows=1, ndmin=2)
    marker = np.loadtxt(folder / "MCMC_samples_marker_effects_variances_geno.txt", delimiter=",", ndmin=2)
    pi = np.loadtxt(folder / "MCMC_samples_pi_geno.txt", delimiter=",", ndmin=1)
    if family == "BayesR":
        if pi.shape != (4 * retained,):
            raise ValueError(f"{folder}: expected four BayesR probabilities per saved draw")
        pi = pi.reshape(retained, 4)
        if not np.allclose(pi.sum(axis=1), 1, rtol=0, atol=1e-6) or np.any((pi < 0) | (pi > 1)):
            raise ValueError(f"{folder}: invalid BayesR mixture draws")
        if np.all(pi == pi[0]):
            raise ValueError(f"{folder}: learned BayesR mixture draws did not change")
    else:
        expected = 0 if family == "BayesA" else 0.99
        if pi.shape != (retained,) or not np.allclose(pi, expected, rtol=0, atol=1e-6):
            raise ValueError(f"{folder}: expected fixed Pi={expected} in all {retained} samples")
        pi = pi.reshape(retained, 1)
    marker_columns = 1 if family == "BayesR" else MARKER_COUNT
    for name, values, columns in (("residual", residual, 1), ("marker", marker, marker_columns)):
        if values.shape != (retained, columns) or not np.isfinite(values).all() or np.any(values <= 0):
            raise ValueError(f"{folder}: invalid {name} variance samples, got {values.shape}")
    return {
        "pi_draw_means": pi.mean(axis=0).tolist(),
        "residual_variance_draw_mean": float(residual.mean()),
        "marker_variance_draw_mean": float(marker.mean()),
    }


def write_join(root, label, ids, truth, fields, arrays):
    joined = root / f"joined_markers_{label}.csv.gz"
    with gzip.open(joined, "wt", compresslevel=3, encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["Marker_ID", "Truth", *(
            f"{route}_{seed}_{field}" for route, seed in arrays for field in fields
        )])
        for index, key in enumerate(ids):
            writer.writerow([key, truth[index], *(value for array in arrays.values() for value in array[index])])


def analyze(root, seeds, passes, burnin):
    keys, truth, causal = read_truth(root / "markers.csv")
    positions = {key: index for index, key in enumerate(keys)}
    holdout_ids, holdout_truth, holdout_genotypes = read_holdout(root, truth)
    metrics, measurements = {}, []
    for family in FAMILIES:
        fields = (*FIELDS, *CLASS_FIELDS) if family == "BayesR" else FIELDS
        for schedule, methods in (("ordinary", ROUTES[:3]), ("fast", ROUTES[3:])):
            label = f"{family}_{schedule}"
            arrays, predictions, checks = {}, {}, {}
            for route in methods:
                checks[route] = {}
                for seed in seeds:
                    folder = root / "runs" / family / route / str(seed)
                    measurements.append(fit_info(folder, family, route, seed, passes, burnin))
                    values = read_summary(folder / "marker_effects_geno.txt", keys, positions, fields)
                    if family == "BayesA" and not np.allclose(values[:, 2], 1.0, rtol=0, atol=1e-6):
                        raise ValueError(f"{folder}: BayesA includes every marker by construction")
                    arrays[route, seed] = values
                    scores = genetic_scores(holdout_genotypes, values[:, 0])
                    predictions[route, seed] = scores
                    checks[route][str(seed)] = {
                        "planted_signs_recovered": int(np.sum(values[causal, 0] * truth[causal] > 0)),
                        "minimum_planted_pip": float(values[causal, 2].min()),
                        "mean_active_markers": float(values[:, 2].sum()),
                        "heldout_against_truth": differences(scores, holdout_truth, holdout_ids),
                        **check_scalar_draws(folder, family, passes - burnin),
                    }
            sample = {}
            for index in (0, 15, len(keys) // 2, len(keys) - 1):
                sample[keys[index]] = {
                    f"{route}:{seed}": dict(zip(fields, values[index].tolist()))
                    for (route, seed), values in arrays.items()
                }
                print(f"{label} joined {keys[index]} " + ", ".join(
                    f"{route}:{seed}={values[index, 0]:+.4g}/{values[index, 2]:.4g}"
                    for (route, seed), values in arrays.items()
                ))
            same_seed = []
            for left, right in combinations(methods, 2):
                for seed in seeds:
                    same_seed.append({
                        "left": left, "right": right, "seed": seed,
                        "heldout_scores": differences(predictions[left, seed], predictions[right, seed], holdout_ids),
                        **compare_arrays(arrays[left, seed], arrays[right, seed], keys, causal, fields),
                    })
            between_seeds = []
            for route in methods:
                for left, right in combinations(seeds, 2):
                    between_seeds.append({
                        "route": route, "left_seed": left, "right_seed": right,
                        "heldout_scores": differences(predictions[route, left], predictions[route, right], holdout_ids),
                        **compare_arrays(arrays[route, left], arrays[route, right], keys, causal, fields),
                    })
            write_join(root, label, keys, truth, fields, arrays)
            with (root / f"joined_holdout_{label}.csv").open("w", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(["ID", "Truth", *(f"{route}_{seed}" for route, seed in predictions)])
                for index, key in enumerate(holdout_ids):
                    writer.writerow([key, holdout_truth[index], *(values[index] for values in predictions.values())])
            metrics[label] = {
                "aligned_marker_count": len(keys), "aligned_marker_sample": sample,
                "aligned_holdout_count": len(holdout_ids),
                "fit_checks": checks, "same_seed_comparisons": same_seed, "between_seed_reference": between_seeds,
            }
    return metrics, measurements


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
            "summary_draws_per_fit": args.passes - args.burnin,
            "comparison_scope": (
                "Within each model and schedule. Estimates use short chains and serve as functional checks."
            ),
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
