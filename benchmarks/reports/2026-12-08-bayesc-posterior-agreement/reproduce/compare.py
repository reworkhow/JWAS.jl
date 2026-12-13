"""Analyze matched JWAS posterior runs on one keyed simulated panel."""

import argparse
import csv
from itertools import combinations
import json
import math
from pathlib import Path
import re
import sys

import arviz as az
import numpy as np


METHODS = ("dense", "dense-fast", "packed-cpu", "packed-cpu-fast", "packed-metal", "packed-metal-fast")
CHAIN_IDS = ("1", "2", "3", "4")
MARKER_FIELDS = ("Estimate", "SD", "Model_Frequency")
TOLERANCES = {
    "causal_effect_max_abs": 0.01, "causal_pip_max_abs": 0.02,
    "holdout_score_rmse": 0.01, "residual_variance_relative": 0.02,
    "marker_variance_relative": 0.05, "Pi_abs": 0.01,
}
SCALAR_NAMES = {
    "residual_variance": ("MCMC_samples_residual_variance.txt", 1),
    "marker_variance": ("MCMC_samples_marker_effects_variances_geno.txt", 0),
    "Pi": ("MCMC_samples_pi_geno.txt", 0),
}
NUMERIC_ID = re.compile(r"[+-]?\d+(?:\.0+)?")


def normalize_id(raw):
    value = raw.strip().strip("'\"").strip()
    if not value:
        raise ValueError("empty ID")
    return str(int(value.split(".", 1)[0])) if NUMERIC_ID.fullmatch(value) else value


def keyed_csv(path, id_field, fields, expected=None):
    rows = {}
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        required = (id_field, *fields)
        if any((reader.fieldnames or []).count(field) != 1 for field in required):
            raise ValueError(f"{path}: missing or duplicated required columns {required!r}")
        for line, row in enumerate(reader, 2):
            try:
                key = normalize_id(row[id_field])
                values = tuple(float(row[field]) for field in fields)
            except (AttributeError, KeyError, TypeError, ValueError) as error:
                raise ValueError(f"{path}:{line}: malformed keyed row") from error
            if key in rows:
                raise ValueError(f"{path}:{line}: duplicate normalized ID {key!r}")
            if not all(map(math.isfinite, values)):
                raise ValueError(f"{path}:{line}: nonfinite value for {key!r}")
            rows[key] = values
    order = list(rows) if expected is None else expected
    expected_set = set(order)
    if len(rows) != len(order) or rows.keys() != expected_set:
        missing = next((key for key in order if key not in rows), None)
        extra = next((key for key in rows if key not in expected_set), None)
        raise ValueError(
            f"{path}: expected {len(expected)} unique IDs, found {len(rows)}; "
            f"first missing={missing!r}, unexpected={extra!r}"
        )
    return order, np.asarray([rows[key] for key in order], dtype=float)


def read_run_metadata(path, folder, draw_count):
    if not path.is_file():
        return None
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if len(rows) != 1:
        raise ValueError(f"{path}: expected one completed run record")
    record = rows[0]
    if tuple(record.get(field) for field in ("scenario", "method", "chain")) != folder.parts[-3:]:
        raise ValueError(f"{path}: run metadata does not identify its directory")
    for field in ("seed", "burnin", "passes"):
        record[field] = int(record[field])
    for field in ("starting_pi", "elapsed_seconds"):
        record[field] = float(record[field])
    if record["passes"] - record["burnin"] != draw_count:
        raise ValueError(f"{path}: metadata disagrees with {draw_count} retained draws")
    return record


def read_intercept(folder):
    path = folder / "location_parameters.txt"
    if not path.is_file():
        return None
    with path.open(encoding="utf-8", newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row.get("Effect") == "intercept"]
    if len(rows) != 1:
        raise ValueError(f"{path}: expected one intercept row")
    value = float(rows[0]["Estimate"])
    if not math.isfinite(value):
        raise ValueError(f"{path}: nonfinite intercept mean")
    return value


def marker_chain(folder, marker_ids, draw_count):
    summary_file = folder / "marker_effects_geno.txt"
    _, summary = keyed_csv(summary_file, "Marker_ID", MARKER_FIELDS, marker_ids)
    if np.any(summary[:, 1] < 0) or np.any((summary[:, 2] < 0) | (summary[:, 2] > 1)):
        raise ValueError(f"{summary_file}: invalid SD or model frequency")

    draws_file = folder / "MCMC_samples_marker_effects_geno_y.txt"
    with draws_file.open(encoding="utf-8", newline="") as stream:
        header = next(csv.reader([stream.readline()]), [])
        header = [normalize_id(value) for value in header]
        if len(header) != len(marker_ids) or len(set(header)) != len(header) or set(header) != set(marker_ids):
            raise ValueError(f"{draws_file}: marker draw columns do not match the expected unique IDs")
        positions = {key: index for index, key in enumerate(header)}
        draws = np.loadtxt(stream, delimiter=",", ndmin=2)
    if draws.shape != (draw_count, len(marker_ids)) or not np.isfinite(draws).all():
        raise ValueError(f"{draws_file}: expected {draw_count} draws for {len(marker_ids)} markers, got {draws.shape}")
    draws = draws[:, [positions[key] for key in marker_ids]]
    scalar = {}
    for name, (basename, skiprows) in SCALAR_NAMES.items():
        path = folder / basename
        values = np.loadtxt(path, delimiter=",", skiprows=skiprows, ndmin=2)
        if values.shape != (draws.shape[0], 1) or not np.isfinite(values).all():
            raise ValueError(f"{path}: expected {draws.shape[0]} finite scalar draws, got {values.shape}")
        scalar[name] = values[:, 0]
    scalar["active_markers"] = np.count_nonzero(draws, axis=1).astype(float)
    discrepancy = np.max(np.abs(summary - np.column_stack(
        (draws.mean(axis=0), draws.std(axis=0), (draws != 0).mean(axis=0)))), axis=0)
    if discrepancy[0] > 3e-5 or discrepancy[2] > 3e-5:
        raise ValueError(f"{summary_file}: saved means or frequencies disagree with keyed draws: {discrepancy}")
    if np.any((scalar["Pi"] < 0) | (scalar["Pi"] > 1)):
        raise ValueError(f"{folder}: invalid Pi values")
    if folder.parent.parent.name == "fixed" and not np.allclose(scalar["Pi"], 0.99, rtol=0, atol=1e-7):
        raise ValueError(f"{folder}: fixed Pi should be 0.99")
    return draws, scalar, discrepancy, read_run_metadata(folder / "run.tsv", folder, draw_count), read_intercept(folder)


def finite(value):
    return float(value) if np.isfinite(value) else None


def diagnostics(values):
    center = float(np.mean(values))
    result = {
        "mean": center, "sd": float(np.std(values)), "rhat": None,
        "rhat_folded": None, "ess_bulk": None, "ess_tail": None,
        "mcse_mean": None, "constant_draws": bool(np.ptp(values) == 0),
    }
    if result["constant_draws"]:
        return result
    result.update(
        rhat=finite(az.rhat(values, method="rank")),
        rhat_folded=finite(az.rhat(values, method="folded")),
        ess_bulk=finite(az.ess(values, method="bulk")),
        ess_tail=finite(az.ess(values, method="tail")),
        mcse_mean=finite(az.mcse(values, method="mean")),
    )
    return result


def correlation(a, b):
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return None
    return finite(np.corrcoef(a, b)[0, 1])


def discrepancies(a, b):
    delta = a - b
    return {
        "pearson_r": correlation(a, b),
        "max_abs": float(np.max(np.abs(delta))),
        "mae": float(np.mean(np.abs(delta))),
        "rmse": float(np.sqrt(np.mean(np.square(delta)))),
    }


def read_inputs(root):
    marker_ids, marker_truth = keyed_csv(root / "markers.csv", "Marker_ID", ("Truth",))
    if len(marker_ids) != 512:
        raise ValueError(f"markers.csv: expected 512 markers, got {len(marker_ids)}")
    marker_truth = marker_truth[:, 0]
    causal = np.flatnonzero(marker_truth)
    if not np.array_equal(causal, np.arange(16)):
        raise ValueError("markers.csv: expected the first 16 marker IDs to be causal")
    holdout_ids, truth = keyed_csv(root / "holdout.csv", "ID", ("Truth",))
    if not holdout_ids:
        raise ValueError("holdout.csv: expected at least one individual")
    geno = np.fromfile(root / "holdout.f32", dtype="<f4")
    if geno.size != len(holdout_ids) * len(marker_ids) or not np.isfinite(geno).all():
        raise ValueError("holdout.f32: dimensions or values do not match the ordered IDs and markers")
    geno = geno.reshape(len(holdout_ids), len(marker_ids)).astype(float)
    truth = truth[:, 0]
    if not np.allclose(geno @ marker_truth, truth, rtol=1e-5, atol=5e-6):
        raise ValueError("holdout.f32: genotypes and keyed truth disagree; check order and centering")
    return marker_ids, marker_truth, causal, holdout_ids, truth, geno


def read_method(folder, marker_ids, marker_truth, causal, holdout_truth, holdout_genotypes, draw_count):
    chains = [marker_chain(folder / chain, marker_ids, draw_count) for chain in CHAIN_IDS]
    if len({fit[0].shape[0] for fit in chains}) != 1:
        raise ValueError(f"{folder}: the four chains retained different numbers of draws")
    draws = np.stack([fit[0] for fit in chains])
    scalar = {
        name: diagnostics(np.stack([fit[1][name] for fit in chains]))
        for name in chains[0][1]
    }
    causal_effects = {marker_ids[i]: diagnostics(draws[:, :, i]) for i in causal}
    causal_pip = {marker_ids[i]: diagnostics((draws[:, :, i] != 0).astype(float)) for i in causal}
    values = np.column_stack(
        (draws.mean(axis=(0, 1)), draws.std(axis=(0, 1)), (draws != 0).mean(axis=(0, 1)))
    )
    prediction = holdout_genotypes @ values[:, 0]
    report = {
        "chains": draws.shape[0],
        "draws_per_chain": draws.shape[1],
        "scalar_diagnostics": scalar,
        "run_metadata": [fit[3] for fit in chains],
        "intercept_mean_by_chain": [fit[4] for fit in chains],
        "intercept_mean": float(np.mean([fit[4] for fit in chains])) if all(
            fit[4] is not None for fit in chains) else None,
        "causal_effect_diagnostics": causal_effects,
        "causal_indicator_diagnostics": causal_pip,
        "causal_signs_recovered": int(np.sum(values[causal, 0] * marker_truth[causal] > 0)),
        "causal_mean_pip": float(values[causal, 2].mean()),
        "null_mean_pip": float(values[marker_truth == 0, 2].mean()),
        "holdout_against_truth": discrepancies(prediction, holdout_truth),
        "max_abs_raw_vs_online_summary": dict(zip(
            MARKER_FIELDS, np.max(np.stack([fit[2] for fit in chains]), axis=0).tolist()
        )),
    }
    return values, prediction, report


def mean_difference(left, right):
    difference = left["mean"] - right["mean"]
    se = None
    if left["mcse_mean"] is not None and right["mcse_mean"] is not None:
        se = math.hypot(left["mcse_mean"], right["mcse_mean"])
    return {
        "difference": difference,
        "combined_mcse_independent_reference": se,
        "approx_95_mc_interval_independent_reference": (
            [difference - 1.96 * se, difference + 1.96 * se] if se is not None else None
        ),
    }


def compare_pair(left, right, a, b, preds, reports, marker_ids, causal, truth):
    effects = discrepancies(a[:, 0], b[:, 0])
    pip = discrepancies(a[:, 2], b[:, 2])
    effects_causal = discrepancies(a[causal, 0], b[causal, 0])
    pip_causal = discrepancies(a[causal, 2], b[causal, 2])
    for result, j in ((effects, 0), (pip, 2)):
        result["max_abs_marker_id"] = marker_ids[int(np.argmax(np.abs(a[:, j] - b[:, j])))]
    for result, j in ((effects_causal, 0), (pip_causal, 2)):
        result["max_abs_marker_id"] = marker_ids[causal[int(np.argmax(np.abs(a[causal, j] - b[causal, j])))]]
    left_report, right_report = reports[left], reports[right]
    scalar_means = {
        name: (
            left_report["scalar_diagnostics"][name]["mean"],
            right_report["scalar_diagnostics"][name]["mean"],
        )
        for name in ("residual_variance", "marker_variance", "Pi")
    }
    def relative_difference(name):
        a_mean, b_mean = scalar_means[name]
        scale = (abs(a_mean) + abs(b_mean)) / 2
        return abs(a_mean - b_mean) / scale if scale else 0.0

    prediction_comparison = discrepancies(preds[left], preds[right])
    observed = {
        "causal_effect_max_abs": effects_causal["max_abs"],
        "causal_pip_max_abs": pip_causal["max_abs"],
        "holdout_score_rmse": prediction_comparison["rmse"],
        "residual_variance_relative": relative_difference("residual_variance"),
        "marker_variance_relative": relative_difference("marker_variance"),
        "Pi_abs": abs(scalar_means["Pi"][0] - scalar_means["Pi"][1]),
    }
    left_intercept, right_intercept = left_report["intercept_mean"], right_report["intercept_mean"]
    return {
        "left": left, "right": right, "matched_marker_count": len(marker_ids),
        "marker_means": effects, "marker_sds": discrepancies(a[:, 1], b[:, 1]), "marker_pips": pip,
        "causal_means": effects_causal, "causal_pips": pip_causal,
        "holdout_predictions": prediction_comparison,
        "intercept_mean_difference": (
            left_intercept - right_intercept if left_intercept is not None and right_intercept is not None else None
        ),
        "point_tolerance_checks": {
            key: {"value": value, "threshold": TOLERANCES[key], "within": value <= TOLERANCES[key]}
            for key, value in observed.items()
        },
        "holdout_rmse_against_truth_difference": (
            left_report["holdout_against_truth"]["rmse"] - right_report["holdout_against_truth"]["rmse"]
        ),
        "null_mean_pip_difference": float(np.mean(a[truth == 0, 2] - b[truth == 0, 2])),
        "scalar_mean_differences": {
            name: mean_difference(left_report["scalar_diagnostics"][name], right_report["scalar_diagnostics"][name])
            for name in left_report["scalar_diagnostics"]
        },
        "causal_effect_mean_differences": {
            key: mean_difference(
                left_report["causal_effect_diagnostics"][key], right_report["causal_effect_diagnostics"][key]
            )
            for key in left_report["causal_effect_diagnostics"]
        },
    }


def write_tables(root, scenario, marker_ids, truth, values, holdout_ids, holdout_truth, predictions):
    marker_path = root / f"joined_markers_{scenario}.csv"
    with marker_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ["Marker_ID", "Truth", *(f"{method}_{field}" for method in METHODS for field in MARKER_FIELDS)]
        )
        writer.writerows(
            (marker, truth[i], *(entry for method in METHODS for entry in values[method][i]))
            for i, marker in enumerate(marker_ids)
        )

    holdout_path = root / f"joined_holdout_{scenario}.csv"
    with holdout_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["ID", "Truth", *METHODS])
        writer.writerows(
            (key, holdout_truth[i], *(predictions[method][i] for method in METHODS))
            for i, key in enumerate(holdout_ids)
        )


def analyze(root, scenario, inputs, draw_count):
    marker_ids, truth, causal, holdout_ids, holdout_truth, holdout_genotypes = inputs
    values, predictions, reports = {}, {}, {}
    for method in METHODS:
        values[method], predictions[method], reports[method] = read_method(
            root / "runs" / scenario / method, marker_ids, truth, causal, holdout_truth,
            holdout_genotypes, draw_count
        )
        print(f"{scenario}/{method}: 4 chains × {reports[method]['draws_per_chain']} draws", flush=True)
    if len({report["draws_per_chain"] for report in reports.values()}) != 1:
        raise ValueError(f"{scenario}: methods have unequal saved draw counts")
    metadata = [item for report in reports.values() for item in report["run_metadata"] if item is not None]
    seeds = [item["seed"] for item in metadata]
    if len(set(seeds)) != len(seeds):
        raise ValueError(f"{scenario}: repeated seeds in the run metadata")
    if metadata and len(metadata) != 24:
        raise ValueError(f"{scenario}: incomplete run metadata ({len(metadata)}/24 chains)")
    for i in (0, 15, len(marker_ids) // 2, len(marker_ids) - 1):
        print(f"{scenario} joined {marker_ids[i]} " + " ".join(
            f"{method}={values[method][i, 0]:+.6g}/{values[method][i, 2]:.6g}" for method in METHODS
        ), flush=True)
    pairs = [
        compare_pair(left, right, values[left], values[right], predictions, reports, marker_ids, causal, truth)
        for left, right in combinations(METHODS, 2)
    ]
    write_tables(root, scenario, marker_ids, truth, values, holdout_ids, holdout_truth, predictions)
    return {"distinct_seeds_verified": len(seeds) == 24, "methods": reports, "comparisons": pairs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("scenario", nargs="?", choices=("fixed", "estimated"))
    parser.add_argument("--draws", type=int, default=1500, help="expected retained draws per chain")
    args = parser.parse_args()
    if args.draws < 4:
        parser.error("at least four draws per chain are required")
    root = args.scratch.resolve()
    try:
        inputs = read_inputs(root)
        scenarios = (
            [args.scenario] if args.scenario is not None
            else sorted(path.name for path in (root / "runs").iterdir() if path.is_dir())
        )
        if not scenarios:
            raise ValueError("no scenario directories found")
        results = {
            "panel_marker_count": len(inputs[0]),
            "causal_marker_count": len(inputs[2]),
            "holdout_count": len(inputs[3]),
            "diagnostics_note": (
                "Rhat uses rank-normalized split and folded split diagnostics. "
                "Diagnostics are undefined for constant traces. Combined MCSE intervals are "
                "Monte Carlo reference intervals under independent-chain assumptions."
            ),
            "point_tolerance_note": (
                "Benchmarks compare point estimates against descriptive tolerances; "
                "these flags do not establish posterior equivalence. Variance differences "
                "are divided by the mean absolute value of the two estimates."
            ),
            "scenarios": {scenario: analyze(root, scenario, inputs, args.draws) for scenario in scenarios},
        }
        suffix = f"_{args.scenario}" if args.scenario is not None else ""
        output = root / f"posterior_comparisons{suffix}.json"
        output.write_text(json.dumps(results, allow_nan=False, indent=2) + "\n", encoding="utf-8")
        print(output)
    except (OSError, ValueError, KeyError, csv.Error) as error:
        print(f"Comparison failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
