"""Compare fixed-Pi JWAS posterior fits on the keyed 50,000-SNP simulation."""

import argparse
import csv
import gzip
from itertools import combinations, islice
import json
import math
from pathlib import Path
import re
import sys

import arviz as az
import numpy as np


METHODS = ("dense", "dense-fast", "packed-cpu", "packed-cpu-fast", "packed-metal", "packed-metal-fast")
CHAIN_IDS = ("1", "2", "3", "4")
EXPECTED_MARKERS = 50_000
EXPECTED_HOLDOUT = 512
BURNIN = 100
FIXED_PI = 0.99
BATCH_SIZE = 20
DRAW_BASENAME = "MCMC_samples_marker_effects_geno_y.txt"
MARKER_FIELDS = ("Estimate", "SD", "Model_Frequency")
TOLERANCES = {
    "causal_effect_max_abs": 0.01, "causal_pip_max_abs": 0.02,
    "holdout_score_rmse": 0.01, "residual_variance_relative": 0.02,
    "marker_variance_relative": 0.05,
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
            f"{path}: expected {len(order)} unique IDs, found {len(rows)}; "
            f"first missing={missing!r}, unexpected={extra!r}"
        )
    return order, np.asarray([rows[key] for key in order], dtype=float)


def read_run_metadata(path, folder, draw_count):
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
    if record["passes"] != BURNIN + draw_count or record["burnin"] != BURNIN:
        raise ValueError(f"{path}: expected {BURNIN} burn-in and {draw_count} retained draws")
    if not math.isclose(record["starting_pi"], FIXED_PI, rel_tol=0, abs_tol=1e-7):
        raise ValueError(f"{path}: expected fixed Pi {FIXED_PI}")
    if not math.isfinite(record["elapsed_seconds"]) or record["elapsed_seconds"] <= 0:
        raise ValueError(f"{path}: invalid elapsed time")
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


def open_marker_draws(folder):
    plain = folder / DRAW_BASENAME
    compressed = folder / f"{DRAW_BASENAME}.gz"
    # A driver may be replacing a completed plain file with its gzip equivalent.
    try:
        return plain, plain.open(encoding="utf-8", newline="")
    except FileNotFoundError:
        return compressed, gzip.open(compressed, "rt", encoding="utf-8", newline="")


def marker_chain(folder, marker_ids, causal, selected_genotypes, draw_count):
    metadata = read_run_metadata(folder / "run.tsv", folder, draw_count)
    summary_file = folder / "marker_effects_geno.txt"
    _, summary = keyed_csv(summary_file, "Marker_ID", MARKER_FIELDS, marker_ids)
    if np.any(summary[:, 1] < 0) or np.any((summary[:, 2] < 0) | (summary[:, 2] > 1)):
        raise ValueError(f"{summary_file}: invalid SD or model frequency")

    nmarkers = len(marker_ids)
    totals = np.zeros((2, nmarkers, 3), dtype=np.float64)
    nbatches = draw_count // BATCH_SIZE
    batch_sums = np.zeros((nbatches, nmarkers), dtype=np.float64)
    causal_draws = np.empty((draw_count, len(causal)), dtype=np.float64)
    selected_scores = np.empty((draw_count, len(selected_genotypes)), dtype=np.float64)
    active_counts = np.empty(draw_count, dtype=np.float64)
    draw_index = 0
    expected_ids = set(marker_ids)
    draws_file, stream = open_marker_draws(folder)
    with stream:
        header = [normalize_id(value) for value in next(csv.reader([stream.readline()]), [])]
        if len(header) != nmarkers or len(set(header)) != nmarkers or set(header) != expected_ids:
            raise ValueError(f"{draws_file}: marker draw columns do not match the expected unique IDs")
        reorder = None
        if header != marker_ids:
            positions = {key: index for index, key in enumerate(header)}
            reorder = np.array([positions[key] for key in marker_ids])

        # Small chunks use NumPy's strict CSV parser. Only marker-level moments and
        # the preselected draws survive each chunk, so memory does not grow with chain length.
        while lines := list(islice(stream, 16)):
            if draw_index + len(lines) > draw_count:
                raise ValueError(f"{draws_file}: expected only {draw_count} retained draws")
            chunk = np.loadtxt(lines, delimiter=",", comments=None, dtype=np.float64, ndmin=2)
            if chunk.shape != (len(lines), nmarkers) or not np.isfinite(chunk).all():
                raise ValueError(f"{draws_file}: malformed or nonfinite draw near row {draw_index + 2}")
            for draw in chunk:
                if reorder is not None:
                    draw = draw[reorder]
                nonzero = np.flatnonzero(draw)
                effects = draw[nonzero]
                half = totals[int(draw_index >= draw_count // 2)]
                half[nonzero, 0] += effects
                half[nonzero, 1] += effects * effects
                half[nonzero, 2] += 1
                if draw_index < nbatches * BATCH_SIZE:
                    batch_sums[draw_index // BATCH_SIZE, nonzero] += effects
                active_counts[draw_index] = len(nonzero)
                causal_draws[draw_index] = draw[causal]
                selected_scores[draw_index] = selected_genotypes[:, nonzero] @ effects
                draw_index += 1
    if draw_index != draw_count:
        raise ValueError(f"{draws_file}: expected {draw_count} retained draws, found {draw_index}")

    moments = totals.sum(axis=0) / draw_count
    moments[:, 1] = np.sqrt(np.maximum(0, moments[:, 1] - moments[:, 0] ** 2))
    discrepancy = np.max(np.abs(summary - moments), axis=0)
    if discrepancy[0] > 3e-5 or discrepancy[2] > 3e-5:
        raise ValueError(f"{summary_file}: saved means or frequencies disagree with keyed draws: {discrepancy}")

    scalar = {}
    for name, (basename, skiprows) in SCALAR_NAMES.items():
        path = folder / basename
        values = np.loadtxt(path, delimiter=",", skiprows=skiprows, ndmin=2)
        if values.shape != (draw_count, 1) or not np.isfinite(values).all():
            raise ValueError(f"{path}: expected {draw_count} finite scalar draws, got {values.shape}")
        scalar[name] = values[:, 0]
    if not np.allclose(scalar["Pi"], FIXED_PI, rtol=0, atol=1e-7):
        raise ValueError(f"{folder}: fixed Pi should be {FIXED_PI}")
    if np.any(scalar["residual_variance"] <= 0) or np.any(scalar["marker_variance"] <= 0):
        raise ValueError(f"{folder}: expected positive variance draws")
    scalar["active_markers"] = active_counts
    return {
        "totals": totals,
        "batch_sums": batch_sums,
        "scalar": scalar,
        "causal_draws": causal_draws,
        "selected_scores": selected_scores,
        "discrepancy": discrepancy,
        "metadata": metadata,
        "intercept": read_intercept(folder),
        "marker_draw_source": draws_file.name,
    }


def finite(value):
    return float(value) if np.isfinite(value) else None


def diagnostics(values):
    center = float(np.mean(values))
    result = {
        "mean": center, "sd": float(np.std(values)), "rhat": None,
        "rhat_folded": None, "ess_bulk": None, "ess_tail": None,
        "mcse_mean": None, "constant_draws": bool(np.ptp(values) == 0),
        "chain_means": np.mean(values, axis=1).tolist(),
        "early_chain_means": np.mean(values[:, :values.shape[1] // 2], axis=1).tolist(),
        "late_chain_means": np.mean(values[:, values.shape[1] // 2:], axis=1).tolist(),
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
    if len(marker_ids) != EXPECTED_MARKERS:
        raise ValueError(f"markers.csv: expected {EXPECTED_MARKERS} markers, got {len(marker_ids)}")
    marker_truth = marker_truth[:, 0]
    causal = np.flatnonzero(marker_truth)
    if not np.array_equal(causal, np.arange(16)):
        raise ValueError("markers.csv: expected the first 16 marker IDs to be causal")
    holdout_ids, truth = keyed_csv(root / "holdout.csv", "ID", ("Truth",))
    if len(holdout_ids) != EXPECTED_HOLDOUT:
        raise ValueError(f"holdout.csv: expected {EXPECTED_HOLDOUT} IDs, got {len(holdout_ids)}")
    geno = np.fromfile(root / "holdout.f32", dtype="<f4")
    if geno.size != len(holdout_ids) * len(marker_ids) or not np.isfinite(geno).all():
        raise ValueError("holdout.f32: dimensions or values do not match the ordered IDs and markers")
    geno = geno.reshape(len(holdout_ids), len(marker_ids))
    truth = truth[:, 0]
    if not np.allclose(predict(geno, marker_truth), truth, rtol=1e-5, atol=5e-6):
        raise ValueError("holdout.f32: genotypes and keyed truth disagree; check order and centering")
    return marker_ids, marker_truth, causal, holdout_ids, truth, geno


def predict(genotypes, marker_effects):
    return np.einsum("ij,j->i", genotypes, marker_effects, dtype=np.float64)


def marker_discrepancies(left, right, marker_ids):
    result = discrepancies(left, right)
    largest = int(np.argmax(np.abs(left - right)))
    result.update(max_abs_marker_id=marker_ids[largest], left_at_max=float(left[largest]), right_at_max=float(right[largest]))
    return result


def read_method(folder, marker_ids, marker_truth, causal, holdout_ids, holdout_truth, holdout_genotypes,
                selected_indices, draw_count, chain_ids):
    selected_genotypes = holdout_genotypes[selected_indices].astype(np.float64)
    totals = np.zeros((2, len(marker_ids), 3), dtype=np.float64)
    chains = []
    batch_score_variance = []
    for chain in chain_ids:
        fit = marker_chain(folder / chain, marker_ids, causal, selected_genotypes, draw_count)
        totals += fit.pop("totals")
        batch_sums = fit.pop("batch_sums")
        if len(batch_sums) >= 2:
            batch_means = (batch_sums / BATCH_SIZE).astype(np.float32)
            batch_scores = holdout_genotypes @ batch_means.T
            batch_score_variance.append(np.var(batch_scores, axis=1, ddof=1, dtype=np.float64) / len(batch_sums))
        chains.append(fit)

    scalar = {
        name: diagnostics(np.stack([fit["scalar"][name] for fit in chains]))
        for name in chains[0]["scalar"]
    }
    causal_draws = np.stack([fit["causal_draws"] for fit in chains])
    selected_scores = np.stack([fit["selected_scores"] for fit in chains])
    causal_effects = {marker_ids[i]: diagnostics(causal_draws[:, :, j]) for j, i in enumerate(causal)}
    causal_pip = {
        marker_ids[i]: diagnostics((causal_draws[:, :, j] != 0).astype(np.float64))
        for j, i in enumerate(causal)
    }
    holdout_diagnostics = {
        holdout_ids[i]: diagnostics(selected_scores[:, :, j])
        for j, i in enumerate(selected_indices)
    }
    half_counts = np.array([draw_count // 2, draw_count - draw_count // 2]) * len(chains)
    half_means = totals / half_counts[:, None, None]
    values = totals.sum(axis=0) / (len(chains) * draw_count)
    values[:, 1] = np.sqrt(np.maximum(0, values[:, 1] - values[:, 0] ** 2))
    prediction = predict(holdout_genotypes, values[:, 0])
    early_prediction = predict(holdout_genotypes, half_means[0, :, 0])
    late_prediction = predict(holdout_genotypes, half_means[1, :, 0])
    if not np.allclose(prediction[selected_indices], selected_scores.mean(axis=(0, 1)), rtol=1e-9, atol=1e-10):
        raise ValueError(f"{folder}: selected draw scores disagree with keyed all-marker prediction means")
    holdout_mcse = None
    if batch_score_variance:
        holdout_mcse = np.sqrt(np.sum(batch_score_variance, axis=0)) / len(chains)
    intercepts = [fit["intercept"] for fit in chains]

    report = {
        "chains": len(chains),
        "draws_per_chain": draw_count,
        "scalar_diagnostics": scalar,
        "run_metadata": [fit["metadata"] for fit in chains],
        "marker_draw_sources": [fit["marker_draw_source"] for fit in chains],
        "intercept_mean_by_chain": intercepts,
        "intercept_mean": float(np.mean(intercepts)) if all(value is not None for value in intercepts) else None,
        "causal_effect_diagnostics": causal_effects,
        "causal_indicator_diagnostics": causal_pip,
        "selected_holdout_score_diagnostics": holdout_diagnostics,
        "causal_signs_recovered": int(np.sum(values[causal, 0] * marker_truth[causal] > 0)),
        "causal_mean_pip": float(values[causal, 2].mean()),
        "null_mean_pip": float(values[marker_truth == 0, 2].mean()),
        "holdout_against_truth": discrepancies(prediction, holdout_truth),
        "holdout_batch_mcse": {
            "draws_per_batch": BATCH_SIZE,
            "batches_per_chain": draw_count // BATCH_SIZE,
            "remainder_draws_excluded_from_mcse": draw_count % BATCH_SIZE,
            "rmse_over_holdout": (
                float(np.sqrt(np.mean(np.square(holdout_mcse)))) if holdout_mcse is not None else None
            ),
            "max_over_holdout": float(np.max(holdout_mcse)) if holdout_mcse is not None else None,
        },
        "max_abs_raw_vs_online_summary": dict(zip(
            MARKER_FIELDS, np.max(np.stack([fit["discrepancy"] for fit in chains]), axis=0).tolist()
        )),
        "early_vs_late_retained_draws": {
            "early_draws_per_chain": int(half_counts[0] // len(chains)),
            "late_draws_per_chain": int(half_counts[1] // len(chains)),
            "all_marker_means": marker_discrepancies(half_means[0, :, 0], half_means[1, :, 0], marker_ids),
            "all_marker_pips": marker_discrepancies(half_means[0, :, 2], half_means[1, :, 2], marker_ids),
            "causal_means": discrepancies(half_means[0, causal, 0], half_means[1, causal, 0]),
            "causal_pips": discrepancies(half_means[0, causal, 2], half_means[1, causal, 2]),
            "holdout_scores": discrepancies(early_prediction, late_prediction),
            "early_holdout_against_truth": discrepancies(early_prediction, holdout_truth),
            "late_holdout_against_truth": discrepancies(late_prediction, holdout_truth),
        },
    }
    return values, prediction, report, half_means, (early_prediction, late_prediction), holdout_mcse


def mean_difference(left, right, threshold=None):
    difference = left["mean"] - right["mean"]
    se = None
    interval = None
    if left["mcse_mean"] is not None and right["mcse_mean"] is not None:
        se = math.hypot(left["mcse_mean"], right["mcse_mean"])
        interval = [difference - 1.96 * se, difference + 1.96 * se]
    result = {
        "difference": difference,
        "combined_mcse_independent_reference": se,
        "approx_95_mc_interval_independent_reference": interval,
    }
    if threshold is not None:
        result.update(
            absolute_tolerance=threshold,
            interval_entirely_within_tolerance=(
                max(abs(endpoint) for endpoint in interval) <= threshold if interval is not None else None
            ),
        )
    return result


def compare_pair(left, right, a, b, preds, reports, marker_ids, causal, truth,
                 half_means, half_preds, holdout_mcse):
    causal_ids = [marker_ids[i] for i in causal]
    effects = marker_discrepancies(a[:, 0], b[:, 0], marker_ids)
    pip = marker_discrepancies(a[:, 2], b[:, 2], marker_ids)
    effects_causal = marker_discrepancies(a[causal, 0], b[causal, 0], causal_ids)
    pip_causal = marker_discrepancies(a[causal, 2], b[causal, 2], causal_ids)
    left_report, right_report = reports[left], reports[right]

    scalar_differences = {}
    relative_differences = {}
    for name, lvalue in left_report["scalar_diagnostics"].items():
        rvalue = right_report["scalar_diagnostics"][name]
        tolerance = TOLERANCES.get(f"{name}_relative")
        if tolerance is not None:
            scale = (abs(lvalue["mean"]) + abs(rvalue["mean"])) / 2
            relative_differences[f"{name}_relative"] = abs(lvalue["mean"] - rvalue["mean"]) / scale
            tolerance *= scale
        scalar_differences[name] = mean_difference(lvalue, rvalue, tolerance)

    prediction_comparison = discrepancies(preds[left], preds[right])
    joint_score_noise = None
    if holdout_mcse[left] is not None and holdout_mcse[right] is not None:
        joint_score_noise = float(np.sqrt(np.mean(holdout_mcse[left] ** 2 + holdout_mcse[right] ** 2)))
    prediction_comparison.update(
        mcse_rmse_independent_batch_means=joint_score_noise,
        rmse_over_mcse_rmse=prediction_comparison["rmse"] / joint_score_noise if joint_score_noise else None,
    )
    observed = {
        "causal_effect_max_abs": effects_causal["max_abs"],
        "causal_pip_max_abs": pip_causal["max_abs"],
        "holdout_score_rmse": prediction_comparison["rmse"],
        **relative_differences,
    }
    left_intercept, right_intercept = left_report["intercept_mean"], right_report["intercept_mean"]

    def compare_monitored(category, tolerance):
        return {
            key: mean_difference(value, right_report[category][key], tolerance)
            for key, value in left_report[category].items()
        }

    half_differences = {}
    for i, period in enumerate(("early", "late")):
        lhalf, rhalf = half_means[left][i], half_means[right][i]
        half_differences[period] = {
            "all_marker_means": marker_discrepancies(lhalf[:, 0], rhalf[:, 0], marker_ids),
            "all_marker_pips": marker_discrepancies(lhalf[:, 2], rhalf[:, 2], marker_ids),
            "causal_means": discrepancies(lhalf[causal, 0], rhalf[causal, 0]),
            "causal_pips": discrepancies(lhalf[causal, 2], rhalf[causal, 2]),
            "holdout_scores": discrepancies(half_preds[left][i], half_preds[right][i]),
        }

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
        "scalar_mean_differences": scalar_differences,
        "causal_effect_mean_differences": compare_monitored(
            "causal_effect_diagnostics", TOLERANCES["causal_effect_max_abs"]
        ),
        "causal_pip_differences": compare_monitored(
            "causal_indicator_diagnostics", TOLERANCES["causal_pip_max_abs"]
        ),
        "selected_holdout_mean_score_differences": compare_monitored(
            "selected_holdout_score_diagnostics", TOLERANCES["holdout_score_rmse"]
        ),
        "early_late_comparisons": half_differences,
    }


def write_tables(root, suffix, marker_ids, truth, values, holdout_ids, holdout_truth, predictions, holdout_mcse):
    methods = tuple(values)
    marker_path = root / f"joined_markers_{suffix}.csv"
    with marker_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ["Marker_ID", "Truth", *(f"{method}_{field}" for method in methods for field in MARKER_FIELDS)]
        )
        writer.writerows(
            (marker, truth[i], *(entry for method in methods for entry in values[method][i]))
            for i, marker in enumerate(marker_ids)
        )

    holdout_path = root / f"joined_holdout_{suffix}.csv"
    with holdout_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["ID", "Truth", *methods, *(f"{method}_batch_MCSE" for method in methods)])
        writer.writerows(
            (
                key, holdout_truth[i], *(predictions[method][i] for method in methods),
                *(holdout_mcse[method][i] if holdout_mcse[method] is not None else None for method in methods),
            )
            for i, key in enumerate(holdout_ids)
        )


def analyze(root, inputs, draw_count, partial, extra_metal_fast, suffix):
    marker_ids, truth, causal, holdout_ids, holdout_truth, holdout_genotypes = inputs
    values, predictions, reports, half_means, half_preds, holdout_mcse = {}, {}, {}, {}, {}, {}
    selected = np.linspace(0, len(holdout_ids) - 1, 8, dtype=int)
    completed = {}
    missing = []
    for method in METHODS:
        folder = root / "runs" / "fixed" / method
        chain_ids = CHAIN_IDS + ("5", "6") if extra_metal_fast and method == "packed-metal-fast" else CHAIN_IDS
        absent = [chain for chain in chain_ids if not (folder / chain / "run.tsv").is_file()]
        if absent:
            missing.extend(f"{method}/{chain}" for chain in absent)
        else:
            completed[method] = (folder, chain_ids)
    if missing and not partial:
        expected_chains = len(METHODS) * len(CHAIN_IDS) + 2 * extra_metal_fast
        raise ValueError(f"fixed: missing completed chains ({len(missing)}/{expected_chains}): {', '.join(missing)}")
    if not completed:
        raise ValueError("fixed: no method has its complete set of chains")

    for method, (folder, chain_ids) in completed.items():
        method_result = read_method(
            folder, marker_ids, truth, causal, holdout_ids, holdout_truth, holdout_genotypes, selected,
            draw_count, chain_ids
        )
        (values[method], predictions[method], reports[method], half_means[method], half_preds[method],
         holdout_mcse[method]) = method_result
        print(f"fixed/{method}: {len(chain_ids)} chains × {reports[method]['draws_per_chain']} draws", flush=True)

    metadata = [item for report in reports.values() for item in report["run_metadata"]]
    seeds = [item["seed"] for item in metadata]
    if len(set(seeds)) != len(seeds):
        raise ValueError("fixed: repeated seeds in the run metadata")
    sample = {}
    for i in (0, 15, len(marker_ids) // 2, len(marker_ids) - 1):
        sample[marker_ids[i]] = {
            method: {"Estimate": float(values[method][i, 0]), "Model_Frequency": float(values[method][i, 2])}
            for method in values
        }
        print(f"fixed joined {marker_ids[i]} " + " ".join(
            f"{method}={values[method][i, 0]:+.6g}/{values[method][i, 2]:.6g}" for method in values
        ), flush=True)

    pairs = [
        compare_pair(left, right, values[left], values[right], predictions, reports, marker_ids, causal, truth,
                     half_means, half_preds, holdout_mcse)
        for left, right in combinations(values, 2)
    ]
    write_tables(root, suffix, marker_ids, truth, values, holdout_ids, holdout_truth, predictions, holdout_mcse)
    worst = max(pairs, key=lambda item: item["marker_pips"]["max_abs"]) if pairs else None
    return {
        "complete": not missing,
        "missing_chains": missing,
        "verified_distinct_seed_count": len(seeds),
        "selected_holdout_ids": [holdout_ids[i] for i in selected],
        "inspected_marker_rows": sample,
        "worst_all_marker_pip_difference": (
            {"left": worst["left"], "right": worst["right"], **worst["marker_pips"]} if worst else None
        ),
        "methods": reports,
        "comparisons": pairs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("scenario", nargs="?", choices=("fixed",), default="fixed")
    parser.add_argument("--draws", type=int, default=260, help="expected retained draws per chain")
    parser.add_argument("--partial", action="store_true", help="compare only methods with four complete chain records")
    parser.add_argument("--extra-metal-fast", action="store_true", help="include two additional Metal fast-block chains")
    args = parser.parse_args()
    if args.draws < 4:
        parser.error("at least four draws per chain are required")
    if args.partial and args.extra_metal_fast:
        parser.error("choose partial or extended analysis")
    root = args.scratch.resolve()
    try:
        inputs = read_inputs(root)
        suffix = "fixed_extended" if args.extra_metal_fast else "fixed_partial" if args.partial else "fixed"
        results = {
            "panel_marker_count": len(inputs[0]),
            "causal_marker_count": len(inputs[2]),
            "holdout_count": len(inputs[3]),
            "fixed_pi": FIXED_PI,
            "burnin_passes_per_chain": BURNIN,
            "diagnostics_note": (
                "Rhat uses rank-normalized and folded split diagnostics. Diagnostics are undefined for "
                "constant traces. Inclusion is inferred from a nonzero BayesC effect. The selected holdout "
                "scores diagnose the genetic component at eight preselected individuals. Approximate "
                "pointwise 95% intervals quantify Monte Carlo error under independent chain seeds; "
                "they do not include posterior uncertainty or adjust for multiple contrasts."
            ),
            "point_tolerance_note": (
                "Panel-wide and heldout RMSE flags are point differences. Selected heldout intervals "
                "refer to a single individual's mean score, not the RMSE across the holdout. "
                "Variance differences use the mean absolute value of the two estimates as scale. "
                "Constant causal inclusion draws cannot support an estimated MC interval. "
                "The holdout RMS batch-MCSE references use nonoverlapping within-chain batches "
                "and independent chains. The reference can understate uncertainty when dependence "
                "extends across batches. Its comparison with RMSE is descriptive."
            ),
            "scenarios": {"fixed": analyze(root, inputs, args.draws, args.partial, args.extra_metal_fast, suffix)},
        }
        output = root / f"posterior_comparisons_{suffix}.json"
        output.write_text(json.dumps(results, allow_nan=False, indent=2) + "\n", encoding="utf-8")
        print(output)
    except (OSError, ValueError, KeyError, csv.Error, EOFError) as error:
        print(f"Comparison failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
