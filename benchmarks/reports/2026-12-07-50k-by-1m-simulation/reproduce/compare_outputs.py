"""Validate and compare full-width JWAS marker summaries by normalized ID."""

import argparse
from array import array
import csv
from dataclasses import dataclass
import gzip
from itertools import islice
import json
import math
from pathlib import Path
import re
import sys


FIELDS = ("Estimate", "SD", "Model_Frequency")
NUMERIC_ID = re.compile(r"[+-]?\d+(?:\.0+)?")
SCENARIOS = ("sparse", "high")


@dataclass
class Panel:
    index: dict
    samples: dict
    size: int


@dataclass
class Fit:
    name: str
    columns: tuple
    count: int
    settings: dict | None


def marker_id(raw):
    name = raw.strip().strip("'\"").strip()
    if not name:
        raise ValueError("empty marker ID")
    if NUMERIC_ID.fullmatch(name):
        return str(int(name.split(".", 1)[0]))
    return name


def load_panel(root, count):
    path = root / "panel.markerid.txt"
    indexes = {}
    positions = {*range(16), count // 2, count - 1}
    samples = {}
    with path.open(encoding="utf-8") as stream:
        for index, line in enumerate(stream):
            key = marker_id(line)
            if key in indexes:
                raise ValueError(f"{path}:{index + 1}: duplicate normalized ID {key!r}")
            indexes[key] = index
            if index in positions:
                samples[index] = key
    if len(indexes) != count:
        raise ValueError(f"{path}: expected {count:,} IDs, found {len(indexes):,}")
    return Panel(indexes, samples, count)


def settings_from_log(path):
    if not path.is_file():
        return None
    settings = None
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if "RUN_START target " in line:
                if settings is not None:
                    raise ValueError(f"{path}: multiple target runs in one log")
                metadata = line.split("RUN_START target ", 1)[1].split()
                values = dict(field.split("=", 1) for field in metadata)
                integer_fields = ("n", "p", "passes", "chain_length", "seed")
                if not all(field in values for field in (*integer_fields, "pi")):
                    raise ValueError(f"{path}: incomplete target run metadata")
                settings = {field: int(values[field]) for field in integer_fields}
                settings["pi"] = float(values["pi"])
            if "BENCHMARK target " in line and settings is not None:
                return settings
    raise ValueError(f"{path}: no completed target run")


def load_fit(root, name, panel, count, individuals):
    path = root / "runs" / name / "target" / "marker_effects_geno.txt"
    settings = settings_from_log(root / "logs" / f"{name}.log")
    if settings is not None:
        if (settings["n"], settings["p"]) != (individuals, count):
            raise ValueError(
                f"{name}: logged shape {(settings['n'], settings['p'])} "
                f"differs from expected {(individuals, count)}"
            )
        expected_pi = 0.99 if name.endswith("-sparse") else 0.10
        if settings["pi"] != expected_pi:
            raise ValueError(f"{name}: expected Pi={expected_pi}, saw {settings['pi']}")
    columns = tuple(array("d", [0.0]) * count for _ in FIELDS)
    seen = bytearray(count)
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        header = next(reader, [])
        required = ("Marker_ID", *FIELDS)
        if any(header.count(field) != 1 for field in required):
            raise ValueError(f"{path}: expected one each of {required}, got {header}")
        id_column, *value_columns = (header.index(field) for field in required)
        count_seen = 0
        for row in reader:
            if len(row) != len(header):
                raise ValueError(f"{path}:{reader.line_num}: malformed CSV row")
            key = marker_id(row[id_column])
            index = panel.index.get(key)
            if index is None or index >= count:
                raise ValueError(f"{path}:{reader.line_num}: unexpected marker {key!r}")
            if seen[index]:
                raise ValueError(f"{path}:{reader.line_num}: duplicate marker {key!r}")
            seen[index] = 1
            count_seen += 1
            for output, column in zip(columns, value_columns):
                try:
                    value = float(row[column])
                except ValueError as error:
                    raise ValueError(f"{path}:{reader.line_num}: invalid number for {key!r}") from error
                if not math.isfinite(value):
                    raise ValueError(f"{path}:{reader.line_num}: non-finite value for {key!r}")
                output[index] = value
            if columns[1][index] < 0 or not 0 <= columns[2][index] <= 1:
                raise ValueError(f"{path}:{reader.line_num}: invalid SD or inclusion for {key!r}")
    if count_seen != count or 0 in seen:
        missing = next((key for key, i in panel.index.items() if i < count and not seen[i]), None)
        raise ValueError(f"{path}: expected {count:,} unique IDs, got {count_seen:,}; first missing {missing!r}")
    return Fit(name, columns, count, settings)


def fit_summary(fit, panel):
    effects, _, inclusion = fit.columns
    causal = [
        {
            "Marker_ID": panel.samples[i],
            "true_effect": 0.18 if i % 2 == 0 else -0.18,
            "Estimate": effects[i],
            "Model_Frequency": inclusion[i],
        }
        for i in range(16)
    ]
    return {
        "marker_count": fit.count,
        "settings": fit.settings,
        "causal_inclusion_above_zero": sum(inclusion[i] > 0 for i in range(16)),
        "causal_inclusion_at_least_half": sum(inclusion[i] >= 0.5 for i in range(16)),
        "causal_inclusion_all_saved_draws": sum(inclusion[i] == 1.0 for i in range(16)),
        "causal_effect_signs_recovered": sum(row["Estimate"] * row["true_effect"] > 0 for row in causal),
        "causal_mean_inclusion": math.fsum(inclusion[:16]) / 16,
        "noncausal_inclusion_at_least_half": sum(value >= 0.5 for value in islice(inclusion, 16, None)),
        "causal_markers": causal,
    }


def comparison_metrics(x, y):
    count = len(x)
    mean_x, mean_y = math.fsum(x) / count, math.fsum(y) / count
    exact = 0
    absolute = squared = max_error = xx = yy = xy = 0.0
    for a, b in zip(x, y):
        difference = abs(a - b)
        exact += difference == 0.0
        absolute += difference
        squared += difference * difference
        max_error = max(max_error, difference)
        dx, dy = a - mean_x, b - mean_y
        xx += dx * dx
        yy += dy * dy
        xy += dx * dy
    correlation = max(-1.0, min(1.0, xy / math.sqrt(xx * yy))) if xx and yy else None
    return {
        "pearson_r": correlation,
        "exact_matches": exact,
        "max_abs_difference": max_error,
        "mean_abs_difference": absolute / count,
        "rmse": math.sqrt(squared / count),
    }


def compare_packed_pair(cpu, metal, schedule, scenario, panel, writer, full_path):
    # The dense prefixes never enter this function. Both packed sets validated all panel IDs.
    if cpu.count != panel.size or metal.count != panel.size:
        raise ValueError("incomplete CPU / Metal join")
    if cpu.settings is not None and metal.settings is not None and cpu.settings != metal.settings:
        raise ValueError(
            f"{schedule} {scenario}: CPU and Metal run settings differ: "
            f"{cpu.settings!r} vs {metal.settings!r}"
        )

    column_names = tuple(f"{backend}_{field}" for backend in ("CPU", "Metal") for field in FIELDS)
    if full_path is not None:
        temporary = full_path.with_suffix(".tmp")
        with gzip.open(temporary, "wt", compresslevel=1, newline="", encoding="utf-8") as stream:
            full_writer = csv.writer(stream)
            full_writer.writerow(("Marker_ID", *column_names))
            columns = (*cpu.columns, *metal.columns)
            for key, index in panel.index.items():
                full_writer.writerow((key, *(column[index] for column in columns)))
        temporary.replace(full_path)

    for index, key in panel.samples.items():
        cpu_values = tuple(column[index] for column in cpu.columns)
        metal_values = tuple(column[index] for column in metal.columns)
        writer.writerow((schedule, scenario, key, index + 1, index < 16, *cpu_values, *metal_values))
        if index in (0, panel.size // 2, panel.size - 1):
            print(f"{schedule}/{scenario} joined {key} CPU={cpu_values} Metal={metal_values}", flush=True)
    return {
        "matched_marker_count": panel.size,
        "settings_confirmed": cpu.settings is not None and metal.settings is not None,
        "fields": {
            field: comparison_metrics(left, right)
            for field, left, right in zip(FIELDS, cpu.columns, metal.columns)
        },
    }


def run(args):
    root = args.scratch.resolve()
    panel = load_panel(root, args.panel_size)
    summaries = {}
    comparisons = {}
    skipped_dense = []
    sample_path = root / "joined_marker_sample.csv"
    temporary = root / ".joined_marker_sample.tmp"
    with temporary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            ("Schedule", "Scenario", "Marker_ID", "Fixture_Position", "Causal",
             *(f"CPU_{field}" for field in FIELDS), *(f"Metal_{field}" for field in FIELDS))
        )
        for schedule in ("ordinary", "fast"):
            suffix = "-fast" if schedule == "fast" else ""
            for scenario in SCENARIOS:
                cpu = load_fit(root, f"packed-cpu{suffix}-{scenario}", panel, panel.size, args.individuals)
                metal = load_fit(root, f"packed-metal{suffix}-{scenario}", panel, panel.size, args.individuals)
                full_path = root / f"joined-{schedule}-{scenario}.csv.gz" if args.save_full_joins else None
                comparisons[f"{schedule}/{scenario}"] = compare_packed_pair(
                    cpu, metal, schedule, scenario, panel, writer, full_path)
                summaries[cpu.name] = fit_summary(cpu, panel)
                summaries[metal.name] = fit_summary(metal, panel)
                del cpu, metal

                dense_name = f"dense{suffix}-{scenario}"
                dense_folder = root / "runs" / dense_name
                dense_log = root / "logs" / f"{dense_name}.log"
                if dense_folder.exists() or dense_log.exists() or args.require_dense:
                    dense = load_fit(root, dense_name, panel, args.dense_markers, args.individuals)
                    summaries[dense.name] = fit_summary(dense, panel)
                    del dense
                else:
                    skipped_dense.append(dense_name)
    temporary.replace(sample_path)
    result_path = root / "comparison_metrics.json"
    result_path.write_text(
        json.dumps(
            {"panel_markers": panel.size, "comparisons": comparisons, "fits": summaries,
             "dense_runs_not_present": skipped_dense, "joined_sample": sample_path.name},
            indent=2, allow_nan=False
        ) + "\n", encoding="utf-8"
    )
    print(f"Saved {result_path} and {sample_path}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--panel-size", type=int, default=1_000_000)
    parser.add_argument("--individuals", type=int, default=50_000)
    parser.add_argument("--dense-markers", type=int, default=50_000)
    parser.add_argument("--require-dense", action="store_true")
    parser.add_argument("--save-full-joins", action="store_true")
    args = parser.parse_args()
    if not 16 <= args.dense_markers <= args.panel_size or args.individuals < 1:
        parser.error("need at least 16 dense markers, at most panel size, and positive individuals")
    try:
        run(args)
    except (OSError, ValueError, csv.Error) as error:
        print(f"Comparison failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
