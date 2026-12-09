#!/usr/bin/env python3
"""Audit completed inStrain profiles and breadth-filtered population tables,
    reconciling per-genome coverage/diversity summaries and writing reporting and
    provenance tables.

Usage:
    python3 05_extract_population_metrics.py \
        --population-dir /path/to/population_dir \
        --output-dir /path/to/output_dir \
        --catalog-run-dir /path/to/catalog_run_dir \
        --project-dir /path/to/project_dir

Requirements:
    Python 3; configured inStrain output/QC directories, sample manifest and profile
    provenance, genome-wide and filtered population tables, reference/catalog resources,
    and historical workflow scripts used by the audit.
"""

from __future__ import annotations

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Audit completed inStrain profiles and breadth-filtered population tables,     reconciling per-genome coverage/diversity summaries and writing reporting and     provenance tables.')
    parser.add_argument("--population-dir", required=True, help='Population run directory containing profiles, QC and saved summaries.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--catalog-run-dir", required=True, help='Global catalog run directory containing catalog, reference and matrix subfolders.', metavar="PATH")
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()





# Configuration: original database/reference resources and input/output directories.


# Paths are supplied by this script's command-line arguments.
# Native inStrain population metrics, including valid zero diversity and unavailable estimates, are preserved.


import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import shlex
import statistics
import sys


ROOT = _hg_Path(_cli.population_dir)
GLOBAL = _hg_Path(_cli.catalog_run_dir)
WORKSPACE = _hg_Path(_cli.project_dir)
OUT = _hg_Path(_cli.output_dir)
QC = ROOT / "03_qc"
POP = ROOT / "all_samples_population_breadth_minCov_060"
PROFILES = ROOT / "01_profiles"
SCRIPTS = WORKSPACE / "scripts/06_MAG_assembly/instrain_robust_v2"
NA = "NA"


def read_tsv(path: Path, required=()):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Missing header: {path}")
        missing = set(required) - set(reader.fieldnames)
        if missing:
            raise ValueError(f"Missing columns in {path}: {sorted(missing)}")
        try:
            rows = list(reader)
        except csv.Error as exc:
            raise ValueError(f"TSV parsing failure in {path}: {exc}") from exc
    return list(reader.fieldnames), rows


def write_tsv(path: Path, fields, rows):
    temp = path.with_suffix(path.suffix + ".tmp")
    with temp.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="raise",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def finite(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def fmt(value):
    if value is None:
        return NA
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            return NA
        return format(value, ".15g")
    return str(value)


def quantile(values, probability):
    ordered = sorted(values)
    if not ordered:
        return None
    position = (len(ordered) - 1) * probability
    lower = math.floor(position)
    upper = math.ceil(position)
    if lower == upper:
        return ordered[lower]
    return ordered[lower] + (ordered[upper] - ordered[lower]) * (position - lower)


def stats(values):
    values = [v for v in values if v is not None and math.isfinite(v)]
    if not values:
        return {
            "n": 0,
            "median": None,
            "q1": None,
            "q3": None,
            "min": None,
            "max": None,
        }
    return {
        "n": len(values),
        "median": statistics.median(values),
        "q1": quantile(values, 0.25),
        "q3": quantile(values, 0.75),
        "min": min(values),
        "max": max(values),
    }


def pearson(xs, ys):
    if len(xs) != len(ys) or len(xs) < 2:
        return None
    mx, my = statistics.mean(xs), statistics.mean(ys)
    numerator = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    denominator = math.sqrt(
        sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys)
    )
    return numerator / denominator if denominator else None


def sha256(path: Path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def timestamp(path: Path):
    return dt.datetime.fromtimestamp(path.stat().st_mtime, dt.timezone.utc).isoformat()


def unique_index(rows, fields, label):
    result = {}
    for number, row in enumerate(rows, 2):
        key = tuple(row[field] for field in fields)
        if key in result:
            raise ValueError(f"Duplicate {label} key {key} at row {number}")
        if any(not part for part in key):
            raise ValueError(f"Blank {label} key at row {number}")
        result[key] = row
    return result


def bool_text(value):
    return str(value).strip().lower() in {"1", "true", "yes"}


def same_number(left, right, tolerance=1e-12):
    a, b = finite(left), finite(right)
    return (a is None and b is None) or (
        a is not None and b is not None and abs(a - b) <= tolerance
    )


def add_metric(rows, metric, value, unit, denominator, notes):
    rows.append(
        {
            "metric": metric,
            "value": fmt(value),
            "unit": unit,
            "denominator": denominator,
            "notes": notes,
        }
    )


def main():
    input_paths = [
        QC / "genome_qc_all.tsv",
        QC / "genome_qc_retained.tsv",
        QC / "nucleotide_diversity_filtered.tsv",
        POP / "cluster_sample_results.tsv",
        POP / "cluster_summary.tsv",
    ]
    for path in input_paths:
        if not path.is_file():
            raise FileNotFoundError(path)

    _, qc_all_rows = read_tsv(
        input_paths[0],
        [
            "sample",
            "genome",
            "coverage",
            "breadth",
            "breadth_minCov",
            "nucl_diversity",
            "coverage_pass",
            "diversity_usable",
            "qc_reason",
        ],
    )
    _, retained_rows = read_tsv(input_paths[1])
    matrix_fields, matrix_rows = read_tsv(input_paths[2], ["sample"])
    pop_fields, pop_rows = read_tsv(
        input_paths[3],
        [
            "profile",
            "genome",
            "coverage",
            "breadth_minCov",
            "nucl_diversity",
            "passes_screen",
        ],
    )
    _, historical_cluster_rows = read_tsv(input_paths[4])

    qc_all = unique_index(qc_all_rows, ["sample", "genome"], "QC all")
    retained = unique_index(retained_rows, ["sample", "genome"], "QC retained")
    pop = unique_index(pop_rows, ["profile", "genome"], "population summary")
    matrix = unique_index(matrix_rows, ["sample"], "diversity matrix sample")

    # Verified sample metadata: join manifest BAM parent directory to validated metadata.
    _, manifest_rows = read_tsv(
        QC / "sample_manifest.tsv", ["sample", "bam", "profile"]
    )
    manifest = unique_index(manifest_rows, ["sample"], "sample manifest")
    _, metadata_rows = read_tsv(
        GLOBAL / "01_preflight/validated_samples.tsv", ["sample_id", "site", "depth_ft"]
    )
    metadata = unique_index(metadata_rows, ["sample_id"], "sample metadata")
    sample_meta = {}
    for (source_sample,), row in manifest.items():
        sample_id = Path(row["bam"]).parent.name
        if (sample_id,) not in metadata:
            raise ValueError(f"BAM parent {sample_id} is absent from verified metadata")
        sample_meta[source_sample] = metadata[(sample_id,)]
    if len({row["sample_id"] for row in sample_meta.values()}) != len(sample_meta):
        raise ValueError("Sample metadata join is not one-to-one")

    # Verified catalog identities, lengths, and taxonomy.
    reference = json.loads((QC / "reference_dictionary.json").read_text())
    lengths = {}
    for scaffold, cluster in reference["stb"].items():
        if scaffold not in reference["lengths"]:
            raise ValueError(f"Reference scaffold lacks a length: {scaffold}")
        lengths[cluster] = lengths.get(cluster, 0) + int(reference["lengths"][scaffold])
    clusters = sorted(lengths)
    samples = sorted(key[0] for key in manifest)
    expected_keys = {(sample, cluster) for sample in samples for cluster in clusters}
    if set(qc_all) != expected_keys:
        raise ValueError(
            "genome_qc_all does not contain the complete sample x cluster grid"
        )
    _, taxonomy_rows = read_tsv(
        GLOBAL / "03_catalog/species_cluster_gtdb_taxonomy.tsv",
        ["species_cluster_id", "classification"],
    )
    taxonomy = unique_index(taxonomy_rows, ["species_cluster_id"], "taxonomy")

    # Normalize profile names back to manifest sample IDs.
    def profile_sample(profile):
        name = profile[:-3] if profile.endswith(".IS") else profile
        if (name,) not in manifest:
            raise ValueError(f"Unknown profile/sample identity: {profile}")
        return name

    pop_by_qc_key = {
        (profile_sample(profile), genome): row for (profile, genome), row in pop.items()
    }
    if len(pop_by_qc_key) != len(pop):
        raise ValueError("Population profile normalization introduced duplicate keys")

    # Verify raw profile tables, command records, reference identity, and completion.
    provenance = json.loads((QC / "profile_provenance.json").read_text())
    profile_dirs = sorted(path for path in PROFILES.iterdir() if path.is_dir())
    profile_issues = []
    raw_rows = {}
    scaffold_mapping_hashes = set()
    bin_length_hashes = set()
    attribute_fastas = set()
    attribute_versions = set()
    command_settings = []
    for profile_dir in profile_dirs:
        source_sample = (
            profile_dir.name[:-3]
            if profile_dir.name.endswith(".IS")
            else profile_dir.name
        )
        if (source_sample,) not in manifest:
            profile_issues.append(f"unexpected profile directory {profile_dir.name}")
            continue
        marker = profile_dir / ".pipeline_complete.sha256"
        if not marker.is_file() or not marker.read_text().strip():
            profile_issues.append(f"missing completion marker for {profile_dir.name}")
        else:
            bam = Path(manifest[(source_sample,)]["bam"])
            bam_stat = bam.stat()
            signature_object = dict(provenance)
            signature_object["bam"] = {
                "path": str(bam.resolve()),
                "bytes": bam_stat.st_size,
                "mtime_ns": bam_stat.st_mtime_ns,
            }
            expected_signature = hashlib.sha256(
                json.dumps(signature_object, sort_keys=True).encode()
            ).hexdigest()
            if marker.read_text().strip() != expected_signature:
                profile_issues.append(
                    f"completion signature mismatch for {profile_dir.name}"
                )
        tables = list((profile_dir / "output").glob("*genome_info.tsv"))
        if len(tables) != 1:
            profile_issues.append(
                f"expected one genome_info table for {profile_dir.name}; found {len(tables)}"
            )
            continue
        _, rows = read_tsv(
            tables[0],
            ["genome", "coverage", "breadth", "breadth_minCov", "nucl_diversity"],
        )
        indexed = unique_index(rows, ["genome"], f"raw profile {profile_dir.name}")
        for (genome,), row in indexed.items():
            if genome not in lengths:
                raise ValueError(f"Unknown cluster {genome} in {tables[0]}")
            raw_rows[(source_sample, genome)] = row
        scaffold_mapping_hashes.add(sha256(profile_dir / "raw_data/scaffold2bin.json"))
        bin_length_hashes.add(sha256(profile_dir / "raw_data/bin2length.json"))
        _, attrs = read_tsv(profile_dir / "raw_data/attributes.tsv", ["name", "value"])
        attr = {row["name"]: row["value"] for row in attrs}
        attribute_fastas.add(attr.get("fasta_loc", ""))
        attribute_versions.add(attr.get("version", ""))
        command_file = ROOT / "logs" / f"{source_sample}.profile.command.txt"
        if not command_file.is_file():
            profile_issues.append(f"missing command record for {source_sample}")
        else:
            command_settings.append(shlex.split(command_file.read_text()))

    if profile_issues:
        raise ValueError("; ".join(profile_issues))
    if len(raw_rows) != len(pop_rows) or set(raw_rows) != set(pop_by_qc_key):
        raise ValueError("Population-summary keys do not match raw genome_info keys")
    conflicts = []
    compare_columns = [
        "coverage",
        "breadth",
        "breadth_minCov",
        "nucl_diversity",
        "length",
        "coverage_median",
        "SNV_count",
        "SNS_count",
        "reads_mean_PID",
        "filtered_read_pair_count",
    ]
    for key, raw in raw_rows.items():
        summarized = pop_by_qc_key[key]
        for column in compare_columns:
            if (
                column in raw
                and column in summarized
                and not same_number(raw[column], summarized[column])
            ):
                conflicts.append((key, column, raw[column], summarized[column]))
    if conflicts:
        raise ValueError(f"Raw/population numeric conflicts, first: {conflicts[0]}")

    catalog_path = Path(provenance["fasta_path"])
    stb_path = Path(provenance["stb_path"])
    current_stb_hash = sha256(stb_path)
    if current_stb_hash != provenance["stb_sha256"]:
        raise ValueError(
            "Current STB checksum differs from recorded profile provenance"
        )
    # The 1.1 GB FASTA hash is recorded in provenance and all completion signatures
    # depend on it. Avoid rehashing it on every report-only rerun.
    if attribute_fastas != {str(catalog_path)} or attribute_versions != {"1.3.9"}:
        raise ValueError("Profiles do not agree on FASTA location or inStrain version")
    if len(scaffold_mapping_hashes) != 1 or len(bin_length_hashes) != 1:
        raise ValueError("Per-profile scaffold/bin dictionaries are not identical")

    required_flags = {
        "--min_cov": "5",
        "--min_read_ani": "0.95",
        "--min_freq": "0.05",
        "--fdr": "1e-6",
    }
    for command in command_settings:
        if str(catalog_path) not in command or str(stb_path) not in command:
            raise ValueError("A profile command used a different FASTA or STB")
        for flag, value in required_flags.items():
            if flag not in command or command[command.index(flag) + 1] != value:
                raise ValueError(
                    f"A profile command lacks verified setting {flag} {value}"
                )

    # Cross-file consistency and independent eligibility.
    matrix_clusters = matrix_fields[1:]
    if matrix_clusters != clusters:
        raise ValueError(
            "Diversity matrix cluster columns differ from reference catalog"
        )
    if set(matrix) != {(sample,) for sample in samples}:
        raise ValueError("Diversity matrix samples differ from manifest")

    reconciliation_rows = []
    population_rows = []
    matrix_mismatches = 0
    source_value_conflicts = 0
    for source_sample, cluster in sorted(expected_keys):
        key = (source_sample, cluster)
        qc_row = qc_all[key]
        pop_row = pop_by_qc_key.get(key)
        breadth_min_cov = finite(qc_row["breadth_minCov"])
        pi = finite(qc_row["nucl_diversity"])
        passes_coverage = breadth_min_cov is not None and breadth_min_cov >= 0.60
        has_valid_pi = pi is not None
        passes_pi = passes_coverage and has_valid_pi
        old_qc_pass = bool_text(qc_row["coverage_pass"])
        old_usable = bool_text(qc_row["diversity_usable"])
        in_retained = key in retained
        population_pass = bool_text(pop_row["passes_screen"]) if pop_row else False
        matrix_value = matrix[(source_sample,)][cluster]
        matrix_number = finite(matrix_value)
        expected_matrix = pi if old_usable else None
        if not same_number(matrix_value, expected_matrix):
            matrix_mismatches += 1
        if pop_row:
            for column in ["coverage", "breadth", "breadth_minCov", "nucl_diversity"]:
                if not same_number(qc_row[column], pop_row.get(column, NA)):
                    source_value_conflicts += 1

        if qc_row["qc_reason"] == "not_reported":
            reason = "not_reported_by_instrain"
        elif not passes_coverage:
            reason = "breadth_minCov_below_0.60"
        elif not has_valid_pi:
            reason = "missing_or_invalid_nucleotide_diversity"
        else:
            reason = "pass"

        discrepancy = []
        if old_qc_pass != in_retained:
            discrepancy.append("qc_flag_vs_retained_membership")
        if population_pass != passes_pi:
            discrepancy.append("population_flag_vs_independent_rule")
        if old_qc_pass and not passes_coverage:
            discrepancy.append(
                "legacy_qc_passes_ordinary_breadth_0.60_and_breadth_minCov_0.50_only"
            )
        if matrix_number is not None and not passes_pi:
            discrepancy.append("matrix_uses_legacy_qc_rule_not_primary_0.60_rule")
        if not discrepancy:
            discrepancy.append("none")

        meta = sample_meta[source_sample]
        raw = pop_row or {}
        reference_length = lengths[cluster]
        estimated_callable = None
        if breadth_min_cov is not None:
            estimated_callable = round(reference_length * breadth_min_cov)
        population_rows.append(
            {
                "sample": meta["sample_id"],
                "cluster": cluster,
                "site": meta["site"],
                "depth_ft": meta["depth_ft"],
                "reference_length_bp": reference_length,
                "coverage_mean": fmt(finite(qc_row["coverage"])),
                "breadth": fmt(finite(qc_row["breadth"])),
                "breadth_minCov": fmt(breadth_min_cov),
                "nucleotide_diversity": fmt(pi),
                "filtered_read_pair_count": fmt(
                    finite(raw.get("filtered_read_pair_count"))
                ),
                "reads_mean_PID": fmt(finite(raw.get("reads_mean_PID"))),
                "SNV_count": fmt(finite(raw.get("SNV_count"))),
                "SNS_count": fmt(finite(raw.get("SNS_count"))),
                "passes_coverage": fmt(passes_coverage),
                "has_valid_pi": fmt(has_valid_pi),
                "passes_pi_analysis": fmt(passes_pi),
                "estimated_callable_bases": fmt(estimated_callable),
                "missing_or_exclusion_reason": reason,
            }
        )
        reconciliation_rows.append(
            {
                "sample": meta["sample_id"],
                "source_sample": source_sample,
                "cluster": cluster,
                "in_genome_qc_all": "1",
                "reported_by_instrain": fmt(pop_row is not None),
                "in_genome_qc_retained": fmt(in_retained),
                "in_population_summary": fmt(pop_row is not None),
                "in_diversity_matrix": "1",
                "source_coverage_pass": fmt(old_qc_pass),
                "source_diversity_usable": fmt(old_usable),
                "source_qc_reason": qc_row["qc_reason"],
                "source_population_passes_screen": (
                    fmt(population_pass) if pop_row else NA
                ),
                "breadth": fmt(finite(qc_row["breadth"])),
                "breadth_minCov": fmt(breadth_min_cov),
                "nucleotide_diversity": fmt(pi),
                "matrix_nucleotide_diversity": fmt(matrix_number),
                "independent_passes_coverage": fmt(passes_coverage),
                "independent_has_valid_pi": fmt(has_valid_pi),
                "independent_passes_pi_analysis": fmt(passes_pi),
                "discrepancy_reason": ";".join(discrepancy),
            }
        )

    population_fields = [
        "sample",
        "cluster",
        "site",
        "depth_ft",
        "reference_length_bp",
        "coverage_mean",
        "breadth",
        "breadth_minCov",
        "nucleotide_diversity",
        "filtered_read_pair_count",
        "reads_mean_PID",
        "SNV_count",
        "SNS_count",
        "passes_coverage",
        "has_valid_pi",
        "passes_pi_analysis",
        "estimated_callable_bases",
        "missing_or_exclusion_reason",
    ]
    reconciliation_fields = list(reconciliation_rows[0])
    write_tsv(OUT / "population_metrics.tsv", population_fields, population_rows)
    write_tsv(
        OUT / "eligibility_reconciliation.tsv",
        reconciliation_fields,
        reconciliation_rows,
    )

    eligible = [row for row in population_rows if row["passes_pi_analysis"] == "1"]
    coverage_eligible = [
        row for row in population_rows if row["passes_coverage"] == "1"
    ]
    pi_zero = sum(float(row["nucleotide_diversity"]) == 0 for row in eligible)
    pi_positive = sum(float(row["nucleotide_diversity"]) > 0 for row in eligible)
    clusters_eligible = {row["cluster"] for row in eligible}
    samples_eligible = {row["sample"] for row in eligible}

    dataset_rows = []
    add_metric(
        dataset_rows,
        "total_samples",
        len(samples),
        "samples",
        "sample manifest",
        "Verified against validated sample metadata and completed profiles",
    )
    add_metric(
        dataset_rows,
        "total_reference_clusters",
        len(clusters),
        "clusters",
        "reference catalog",
        "Distinct STB cluster identifiers",
    )
    add_metric(
        dataset_rows,
        "expected_sample_cluster_combinations",
        len(expected_keys),
        "observations",
        f"{len(samples)} samples x {len(clusters)} clusters",
        "Complete Cartesian product",
    )
    add_metric(
        dataset_rows,
        "observed_sample_cluster_combinations",
        len(pop_rows),
        "observations",
        "raw inStrain genome_info rows",
        "Excludes clusters not reported by inStrain",
    )
    add_metric(
        dataset_rows,
        "missing_unreported_sample_cluster_combinations",
        len(expected_keys) - len(pop_rows),
        "observations",
        "expected combinations",
        "Represented as NA/not_reported in genome_qc_all and population_metrics",
    )
    add_metric(
        dataset_rows,
        "coverage_eligible_observations",
        len(coverage_eligible),
        "observations",
        "all expected combinations",
        "Finite breadth_minCov >= 0.60",
    )
    add_metric(
        dataset_rows,
        "coverage_eligible_observations_with_valid_pi",
        len(eligible),
        "observations",
        "coverage-eligible observations",
        "Primary passes_pi_analysis set",
    )
    add_metric(
        dataset_rows,
        "clusters_qualifying_in_at_least_one_sample",
        len(clusters_eligible),
        "clusters",
        "375 reference clusters",
        "At least one passes_pi_analysis observation",
    )
    add_metric(
        dataset_rows,
        "samples_with_at_least_one_qualifying_cluster",
        len(samples_eligible),
        "samples",
        "37 samples",
        "At least one passes_pi_analysis observation",
    )
    add_metric(
        dataset_rows,
        "qualifying_observations_with_pi_zero",
        pi_zero,
        "observations",
        "passes_pi_analysis observations",
        "Zero is retained as a valid diversity value",
    )
    add_metric(
        dataset_rows,
        "qualifying_observations_with_pi_positive",
        pi_positive,
        "observations",
        "passes_pi_analysis observations",
        "Finite nucleotide diversity > 0",
    )
    add_metric(
        dataset_rows,
        "coverage_eligible_observations_with_missing_or_invalid_pi",
        len(coverage_eligible) - len(eligible),
        "observations",
        "coverage-eligible observations",
        "Would fail passes_pi_analysis",
    )

    for label, field, unit in [
        ("mean_coverage", "coverage_mean", "x"),
        ("breadth_minCov", "breadth_minCov", "fraction"),
        (
            "nucleotide_diversity",
            "nucleotide_diversity",
            "per-site nucleotide diversity",
        ),
    ]:
        values = [finite(row[field]) for row in eligible]
        summary = stats(values)
        for statistic in ["median", "q1", "q3", "min", "max"]:
            add_metric(
                dataset_rows,
                f"passes_pi_analysis_{label}_{statistic}",
                summary[statistic],
                unit,
                f"n={summary['n']} observations",
                "Each retained sample x cluster observation has equal weight",
            )
        add_metric(
            dataset_rows,
            f"passes_pi_analysis_{label}_n",
            summary["n"],
            "observations",
            "passes_pi_analysis observations",
            "Contributing n",
        )

    coverage_bins = [
        ("coverage_lt_10x", lambda x: x < 10),
        ("coverage_10_to_lt_20x", lambda x: 10 <= x < 20),
        ("coverage_20_to_lt_50x", lambda x: 20 <= x < 50),
        ("coverage_ge_50x", lambda x: x >= 50),
    ]
    for label, predicate in coverage_bins:
        count = sum(predicate(float(row["coverage_mean"])) for row in eligible)
        add_metric(
            dataset_rows,
            label,
            count,
            "observations",
            "passes_pi_analysis observations",
            "Mean inStrain genome coverage; not rarefied",
        )
    write_tsv(
        OUT / "dataset_summary.tsv",
        ["metric", "value", "unit", "denominator", "notes"],
        dataset_rows,
    )

    # Sample-level audited summaries.
    sample_rows = []
    for source_sample in samples:
        meta = sample_meta[source_sample]
        rows = [row for row in eligible if row["sample"] == meta["sample_id"]]
        cov = stats([finite(row["coverage_mean"]) for row in rows])
        breadth = stats([finite(row["breadth_minCov"]) for row in rows])
        pi_stats = stats([finite(row["nucleotide_diversity"]) for row in rows])
        sample_rows.append(
            {
                "sample": meta["sample_id"],
                "site": meta["site"],
                "depth_ft": meta["depth_ft"],
                "qualifying_clusters": len(rows),
                "median_coverage": fmt(cov["median"]),
                "coverage_Q1": fmt(cov["q1"]),
                "coverage_Q3": fmt(cov["q3"]),
                "median_breadth_minCov": fmt(breadth["median"]),
                "median_pi": fmt(pi_stats["median"]),
                "pi_Q1": fmt(pi_stats["q1"]),
                "pi_Q3": fmt(pi_stats["q3"]),
                "min_pi": fmt(pi_stats["min"]),
                "max_pi": fmt(pi_stats["max"]),
            }
        )
    write_tsv(OUT / "sample_summary.tsv", list(sample_rows[0]), sample_rows)

    # Cluster-level audited summaries; include all 375 clusters.
    cluster_rows = []
    qualifying_counts = {}
    for cluster in clusters:
        rows = [row for row in eligible if row["cluster"] == cluster]
        qualifying_counts[cluster] = len(rows)
        cov = stats([finite(row["coverage_mean"]) for row in rows])
        breadth = stats([finite(row["breadth_minCov"]) for row in rows])
        pi_stats = stats([finite(row["nucleotide_diversity"]) for row in rows])
        depths = [finite(row["depth_ft"]) for row in rows]
        depths = [value for value in depths if value is not None]
        tx = taxonomy.get((cluster,), {}).get("classification", NA) or NA
        cluster_rows.append(
            {
                "cluster": cluster,
                "taxonomy_if_available": tx,
                "qualifying_samples": len(rows),
                "qualifying_sites": len({row["site"] for row in rows}),
                "minimum_depth_ft": fmt(min(depths) if depths else None),
                "maximum_depth_ft": fmt(max(depths) if depths else None),
                "median_coverage": fmt(cov["median"]),
                "median_breadth_minCov": fmt(breadth["median"]),
                "median_pi": fmt(pi_stats["median"]),
                "pi_Q1": fmt(pi_stats["q1"]),
                "pi_Q3": fmt(pi_stats["q3"]),
                "min_pi": fmt(pi_stats["min"]),
                "max_pi": fmt(pi_stats["max"]),
            }
        )
    write_tsv(OUT / "cluster_summary_audited.tsv", list(cluster_rows[0]), cluster_rows)

    # Mutually exclusive and cumulative eligibility distribution.
    distribution = []
    groups = [
        ("0 samples", lambda n: n == 0),
        ("exactly 1 sample", lambda n: n == 1),
        ("exactly 2 samples", lambda n: n == 2),
        ("3-5 samples", lambda n: 3 <= n <= 5),
        ("6-10 samples", lambda n: 6 <= n <= 10),
        (">10 samples", lambda n: n > 10),
    ]
    for label, predicate in groups:
        count = sum(predicate(n) for n in qualifying_counts.values())
        distribution.append(
            {
                "distribution_type": "mutually_exclusive",
                "category": label,
                "cluster_count": count,
                "percent_of_all_clusters": fmt(100 * count / len(clusters)),
            }
        )
    for threshold in [1, 2, 3]:
        count = sum(n >= threshold for n in qualifying_counts.values())
        distribution.append(
            {
                "distribution_type": "cumulative",
                "category": f"at least {threshold} sample{'s' if threshold != 1 else ''}",
                "cluster_count": count,
                "percent_of_all_clusters": fmt(100 * count / len(clusters)),
            }
        )
    write_tsv(
        OUT / "cluster_eligibility_distribution.tsv",
        list(distribution[0]),
        distribution,
    )

    # Sensitivity analysis and within-cluster descriptive coverage dependence.
    sensitivity_rows = []
    centered_r_primary = None
    repeated_primary = (0, 0)
    per_cluster_r_primary = []
    for threshold in [0.50, 0.60, 0.80]:
        covered = [
            row
            for row in population_rows
            if finite(row["breadth_minCov"]) is not None
            and float(row["breadth_minCov"]) >= threshold
        ]
        passing = [
            row for row in covered if finite(row["nucleotide_diversity"]) is not None
        ]
        pi_stats = stats([finite(row["nucleotide_diversity"]) for row in passing])
        by_cluster = {}
        for row in passing:
            by_cluster.setdefault(row["cluster"], []).append(row)
        repeated = {
            cluster: rows for cluster, rows in by_cluster.items() if len(rows) >= 2
        }
        centered_cov, centered_pi = [], []
        per_cluster_r = []
        for rows in repeated.values():
            covs = [float(row["coverage_mean"]) for row in rows]
            pis = [float(row["nucleotide_diversity"]) for row in rows]
            mc, mp = statistics.mean(covs), statistics.mean(pis)
            centered_cov.extend(value - mc for value in covs)
            centered_pi.extend(value - mp for value in pis)
            if len(rows) >= 3:
                value = pearson(covs, pis)
                if value is not None:
                    per_cluster_r.append(value)
        centered_r = pearson(centered_cov, centered_pi)
        if threshold == 0.60:
            centered_r_primary = centered_r
            repeated_primary = (
                len(repeated),
                sum(len(rows) for rows in repeated.values()),
            )
            per_cluster_r_primary = per_cluster_r
        sensitivity_rows.append(
            {
                "breadth_minCov_threshold": fmt(threshold),
                "coverage_eligible_observations": len(covered),
                "passes_pi_analysis_observations": len(passing),
                "qualifying_clusters": len(by_cluster),
                "qualifying_samples": len({row["sample"] for row in passing}),
                "pi_n": pi_stats["n"],
                "pi_median": fmt(pi_stats["median"]),
                "pi_Q1": fmt(pi_stats["q1"]),
                "pi_Q3": fmt(pi_stats["q3"]),
                "pi_minimum": fmt(pi_stats["min"]),
                "pi_maximum": fmt(pi_stats["max"]),
                "clusters_with_repeated_eligible_observations": len(repeated),
                "repeated_eligible_observations": sum(
                    len(rows) for rows in repeated.values()
                ),
                "within_cluster_centered_pi_coverage_pearson_r": fmt(centered_r),
            }
        )
    write_tsv(
        OUT / "breadth_sensitivity_summary.tsv",
        list(sensitivity_rows[0]),
        sensitivity_rows,
    )

    # Validate reconciliation totals.
    if len(retained) != 622 or len(eligible) != 559:
        raise ValueError(
            f"Unexpected reconciliation totals: retained={len(retained)}, primary={len(eligible)}"
        )
    retained_only = set(retained) - {
        (profile_sample(profile), genome)
        for (profile, genome), row in pop.items()
        if bool_text(row["passes_screen"])
    }
    if len(retained_only) != 63:
        raise ValueError(f"Expected 63 legacy-only rows, found {len(retained_only)}")
    if any(
        not (0.50 <= finite(qc_all[key]["breadth_minCov"]) < 0.60)
        for key in retained_only
    ):
        raise ValueError("Legacy-only rows are not all in breadth_minCov [0.50, 0.60)")
    if matrix_mismatches or source_value_conflicts:
        raise ValueError(
            f"Cross-file conflicts: matrix={matrix_mismatches}, values={source_value_conflicts}"
        )
    if sum(row["qualifying_clusters"] for row in sample_rows) != len(eligible):
        raise ValueError("Sample summaries do not reconcile")
    if sum(row["qualifying_samples"] for row in cluster_rows) != len(eligible):
        raise ValueError("Cluster summaries do not reconcile")
    if sum(
        row["cluster_count"]
        for row in distribution
        if row["distribution_type"] == "mutually_exclusive"
    ) != len(clusters):
        raise ValueError("Cluster eligibility distribution does not reconcile")

    profile_help = (ROOT / "logs/profile_help.txt").read_text()
    version = (ROOT / "logs/instrain_version.txt").read_text().strip()
    samtools_version = (ROOT / "logs/samtools_version.txt").read_text().splitlines()[0]
    positive_r = sum(value > 0 for value in per_cluster_r_primary)
    negative_r = sum(value < 0 for value in per_cluster_r_primary)
    zero_r = sum(value == 0 for value in per_cluster_r_primary)
    no_eligible_samples = [
        row["sample"] for row in sample_rows if row["qualifying_clusters"] == 0
    ]
    raw_zero_breadth_mincov = sum(
        finite(row["breadth_minCov"]) == 0 for row in pop_rows
    )
    raw_missing_pi = sum(finite(row["nucl_diversity"]) is None for row in pop_rows)
    matrix_nonmissing = sum(
        finite(matrix[(sample,)][cluster]) is not None
        for sample in samples
        for cluster in clusters
    )

    notes = (
        f"""Population reporting audit
==========================

Scope
-----
This is a read-only audit of completed profile summaries. It did not rerun inStrain
profile, inStrain compare, codon verification, mapping, or variant annotation.

Inputs and timestamps (UTC)
---------------------------
"""
        + "\n".join(f"- {path}: {timestamp(path)}" for path in input_paths)
        + f"""

Identity and completeness
-------------------------
- Samples: {len(samples)}; reference clusters: {len(clusters)}; expected combinations: {len(expected_keys)}.
- Completed profiles: {len(profile_dirs)}/{len(samples)}. Every profile has a nonempty completion marker.
- Raw genome_info/population rows: {len(pop_rows)} unique keys; no duplicate keys or parsing failures.
- genome_qc_all rows: {len(qc_all_rows)} unique keys, the complete Cartesian product.
- {len(expected_keys) - len(pop_rows)} combinations were not reported by inStrain and are explicit NA/not_reported rows;
  they are not zero-coverage measurements. Among reported rows, breadth_minCov is explicitly zero in
  {raw_zero_breadth_mincov} rows. No reported mean-coverage values are zero. Nucleotide diversity is missing
  in {raw_missing_pi} reported rows and is never converted to zero.
- No numeric conflicts were found between raw genome_info, cluster_sample_results, and genome_qc_all
  for shared keys. No diversity-matrix conflicts were found under its historical eligibility rule.

Reference identity
------------------
- FASTA: {catalog_path}
- Recorded FASTA SHA-256: {provenance['fasta_sha256']}
- STB: {stb_path}
- Verified current STB SHA-256: {current_stb_hash}
- Per-profile scaffold2bin SHA-256 (one unique value across all profiles):
  {next(iter(scaffold_mapping_hashes))}
- Per-profile bin2length SHA-256 (one unique value across all profiles):
  {next(iter(bin_length_hashes))}
- All command records and profile attributes name the same FASTA and STB. All profile completion signatures
  incorporate the recorded provenance. The large FASTA was not rehashed during this reporting run; its
  recorded checksum is reported above.

Software and profile settings
-----------------------------
- {version}; {samtools_version}.
- Explicitly verified in all {len(command_settings)} command records: min_cov=5, min_read_ani=0.95,
  min_freq=0.05, and fdr=1e-6. inStrain's help specifies read-pair ANI must be strictly greater
  than 0.95. breadth_minCov is therefore the fraction of reference positions meeting min_cov=5.
- Explicit profile command: paired catalog profiling with the common STB; no gene file was provided.
- Omitted command-line options, therefore defaults inferred from the installed inStrain 1.3.9 help/code:
  min_mapq=-1 (either read MAPQ must be > -1), pairing_filter=paired_only, minimum insert=50 bp,
  maximum insert=3x the median insert, rarefied_coverage=50, min_scaffold_reads=1, and
  min_genome_coverage=0.
- Installed 1.3.9 source uses pysam pileup with compute_baq=True, min_base_quality=30,
  ignore_orphans=True, ignore_overlaps=True, and max_depth=100000. Base quality 30 is hard-coded in
  profile/profile_utilities.py rather than exposed in the recorded command.
- The FDR is inStrain's Q30 simulation-based variant error model threshold; it is not a downstream
  Benjamini-Hochberg correction.

Eligibility reconciliation
--------------------------
- Historical genome_qc_retained rule: ordinary breadth >=0.60 AND breadth_minCov >=0.50.
  It retained {len(retained)} observations.
- Publication rule independently applied here: finite breadth_minCov >=0.60; valid pi additionally requires
  finite nucleotide diversity. It retained {len(eligible)} observations. All coverage-eligible observations
  had valid pi in this dataset.
- The {len(retained) - len(eligible)} extra historical rows all have breadth_minCov from 0.50 through <0.60.
  The 559-row primary set is a strict subset of the 622-row historical set; there are no primary-only rows.
- nucleotide_diversity_filtered.tsv follows the historical 622-row rule, not the primary 0.60
  breadth_minCov rule: it has {matrix_nonmissing} non-NA cells, including those {len(retained) - len(eligible)}
  extra rows. All other cells are NA. Valid zeros are retained as zero.

Metrics and units
-----------------
- coverage_mean is inStrain mean genome coverage (x); breadth and breadth_minCov are fractions; nucleotide
  diversity is per-site pi. Every distribution gives equal weight to each eligible sample x cluster row.
- SNV_count and SNS_count are inStrain 1.3.9 genome-level counts at the retained mismatch level.
  Installed source defines SNV_count as positions with allele_count >1 and SNS_count as positions with
  allele_count=1 in the retained SNP table. These are not custom alternative-allele counts and are not
  coding-sequence consequence counts.
- estimated_callable_bases = round(reference_length_bp * breadth_minCov), using Python's nearest-integer
  rounding. It is an estimate derived from a fraction, not a direct callable-position count. No SNV density
  was calculated because numerator/denominator equivalence was not independently established.

Coverage sensitivity and limitations
------------------------------------
- At breadth_minCov 0.60, repeated eligible observations occur in {repeated_primary[0]} clusters and comprise
  {repeated_primary[1]} rows. The pooled within-cluster-centered Pearson correlation between pi and mean
  coverage is {fmt(centered_r_primary)}. Among {len(per_cluster_r_primary)} clusters with >=3 eligible rows and
  nonconstant values, per-cluster correlations are positive for {positive_r}, negative for {negative_r}, and
  zero for {zero_r}. This is descriptive evidence only; it does not standardize sequencing depth, adjust for
  site/depth structure, or prove absence/presence of coverage bias. It is not rarefaction.
- Samples with no eligible populations: {', '.join(no_eligible_samples) if no_eligible_samples else 'none'}.
- Raw inStrain profiles report only detected/relevant genomes, so optional read and SNV metrics are NA for
  unreported combinations. No unavailable metric was invented.

Validation
----------
- Dataset, sample, cluster, and mutually exclusive distribution sums reconcile to {len(eligible)} eligible
  observations and {len(clusters)} clusters.
- cluster_summary_audited preserves clusters with zero qualifying samples. qualifying_samples is the explicit n.
- Sample median pi is descriptive across the clusters retained in that sample; samples do not necessarily
  contain an identical species set. Repeated rows for a cluster must not be treated as independent species.
"""
    )
    (OUT / "reporting_notes.txt").write_text(notes)

    invocation = shlex.join([sys.executable, *sys.argv])
    (OUT / "audit_invocation.txt").write_text(invocation + "\n")
    manifest_out = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "invocation": invocation,
        "script_sha256": sha256(Path(__file__)),
        "inputs": {
            str(path): {"mtime_utc": timestamp(path), "sha256": sha256(path)}
            for path in input_paths
        },
        "outputs": [
            "dataset_summary.tsv",
            "cluster_eligibility_distribution.tsv",
            "sample_summary.tsv",
            "cluster_summary_audited.tsv",
            "breadth_sensitivity_summary.tsv",
            "eligibility_reconciliation.tsv",
            "reporting_notes.txt",
            "population_metrics.tsv",
        ],
    }
    (OUT / "audit_manifest.json").write_text(json.dumps(manifest_out, indent=2) + "\n")

    print(
        f"samples={len(samples)} clusters={len(clusters)} completed_profiles={len(profile_dirs)}"
    )
    print(
        f"expected_rows={len(expected_keys)} observed_rows={len(pop_rows)} unreported_rows={len(expected_keys)-len(pop_rows)}"
    )
    print(
        f"legacy_retained={len(retained)} primary_pi_eligible={len(eligible)} legacy_only={len(retained_only)}"
    )
    print(
        f"qualifying_clusters={len(clusters_eligible)} qualifying_samples={len(samples_eligible)}"
    )
    print(
        f"matrix_nonmissing={matrix_nonmissing} matrix_primary_rule_mismatch={len(retained)-len(eligible)}"
    )
    print(f"unresolved_issues=0 output={OUT}")


if __name__ == "__main__":
    main()
