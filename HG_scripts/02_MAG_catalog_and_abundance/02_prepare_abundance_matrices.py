#!/usr/bin/env python3
"""Build sample-by-cluster abundance matrices from CoverM output.

Keep the raw measurements, filter detections by covered fraction, and normalize
the filtered trimmed-mean coverage within each sample. Also write mapping QC.

Usage:
    python3 02_prepare_abundance_matrices.py \
        --samples /path/to/samples.tsv \
        --catalog /path/to/catalog \
        --coverm-dir /path/to/coverm_dir \
        --out /path/to/out

Requirements:
    pandas and NumPy. The sample TSV needs sample_id, site, and depth_ft; the
    catalog TSV needs species_cluster_id. Each sample needs a CoverM wide TSV
    containing all catalog clusters and metrics. SAMtools flagstat files are optional.
"""

import argparse
import re
import sys
from pathlib import Path


def build_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--samples",
        required=True,
        help="Sample metadata TSV with sample_id, site, and depth_ft.",
    )
    parser.add_argument(
        "--catalog",
        required=True,
        help="Species-cluster catalog TSV with species_cluster_id.",
    )
    parser.add_argument(
        "--coverm-dir",
        required=True,
        help="Directory containing one unmodified CoverM wide TSV per sample.",
    )
    parser.add_argument("--out", required=True, help="Directory for generated results.")
    parser.add_argument(
        "--flagstat-dir",
        default="",
        help="Optional directory containing per-sample SAMtools flagstat output.",
    )
    parser.add_argument(
        "--breadth",
        type=float,
        default=0.60,
        help="Minimum covered fraction used to mark a genome as present.",
    )
    return parser


if __name__ == "__main__" and any(flag in sys.argv[1:] for flag in ("--help", "-h")):
    build_parser().parse_args()

# Keep --help available without loading the analysis dependencies.
import pandas as pd
import numpy as np

parser = build_parser()
args = parser.parse_args()
output_dir = Path(args.out)
output_dir.mkdir(parents=True, exist_ok=True)
assert (
    np.isfinite(args.breadth) and 0 < args.breadth <= 1
), "Breadth threshold must be in (0,1]"
samples = pd.read_csv(args.samples, sep="\t")
clusters = pd.read_csv(args.catalog, sep="\t").species_cluster_id.tolist()
assert len(clusters) == len(set(clusters))
metric_headers = {
    "mean": ["Mean"],
    "trimmed_mean": ["Trimmed Mean"],
    "covered_fraction": ["Covered Fraction"],
    "relative_abundance": ["Relative Abundance (%)", "Relative Abundance"],
    "read_count": ["Read Count"],
}
metric_rows = {k: [] for k in metric_headers}
qc_rows = []
for sample in samples.itertuples(index=False):
    coverm_path = Path(args.coverm_dir) / (sample.sample_id + ".tsv")
    assert coverm_path.is_file(), f"Missing CoverM output {coverm_path}"
    coverm_table = pd.read_csv(coverm_path, sep="\t")
    genome_col = coverm_table.columns[0]
    assert (
        coverm_table[genome_col].notna().all()
    ), f"Missing genome identifier in {coverm_path}"
    coverm_table[genome_col] = (
        coverm_table[genome_col]
        .astype(str)
        .str.strip()
        .str.replace(r"\.fn[aa]$", "", regex=True)
    )
    assert (
        not coverm_table[genome_col].duplicated().any()
    ), f"Duplicate genomes in {coverm_path}"
    unmapped = coverm_table[coverm_table[genome_col].str.lower() == "unmapped"]
    assert len(unmapped) <= 1, f"Multiple unmapped rows in {coverm_path}"
    coverm_table = coverm_table[
        coverm_table[genome_col].str.lower() != "unmapped"
    ].set_index(genome_col)
    assert set(coverm_table.index) == set(
        clusters
    ), f"{coverm_path}: unexpected={set(coverm_table.index)-set(clusters)} missing={set(clusters)-set(coverm_table.index)}"
    parsed = {}
    for name, keywords in metric_headers.items():
        matched = [
            c
            for c in coverm_table.columns
            if any(c.strip().endswith(" " + x) or c.strip() == x for x in keywords)
        ]
        if name == "mean":
            matched = [c for c in matched if not c.strip().endswith(" Trimmed Mean")]
        assert (
            len(matched) == 1
        ), f"{coverm_path}: expected one column for {name}, got {matched}"
        metric_values = pd.to_numeric(
            coverm_table.loc[clusters, matched[0]], errors="raise"
        )
        assert (
            metric_values.notna().all()
        ), f"{coverm_path}: missing {name} values; refusing to convert missing measurements to zero"
        assert (
            np.isfinite(metric_values).all() and (metric_values >= 0).all()
        ), f"{coverm_path}: invalid {name}"
        parsed[name] = metric_values
        metric_rows[name].append([sample.sample_id] + metric_values.tolist())
    breadth = parsed["covered_fraction"]
    assert breadth.le(
        1.000001
    ).all(), f"{coverm_path}: breadth must be a fraction (0-1)"
    present = breadth >= args.breadth
    relative_abundance = parsed["relative_abundance"]
    unmapped_pct = np.nan
    if len(unmapped):
        abundance_columns = [
            column
            for column in coverm_table.columns
            if column.strip().endswith(
                (" Relative Abundance (%)", " Relative Abundance")
            )
            or column.strip() in ("Relative Abundance (%)", "Relative Abundance")
        ]
        if abundance_columns:
            unmapped_pct = float(unmapped.iloc[0][abundance_columns[0]])
    assert not len(unmapped) or np.isfinite(
        unmapped_pct
    ), f"{coverm_path}: invalid unmapped relative abundance"
    assert (
        relative_abundance.sum() <= 100.1
    ), f"{coverm_path}: relative abundance sum exceeds 100%, check columns"
    raw_mapped_pct = np.nan
    if args.flagstat_dir:
        flagstat_path = Path(args.flagstat_dir) / (sample.sample_id + ".flagstat.txt")
        if flagstat_path.is_file():
            match = re.search(
                r"^\d+ \+ \d+ primary mapped \(([0-9.]+)%",
                flagstat_path.read_text(),
                re.M,
            )
            if match:
                raw_mapped_pct = float(match.group(1))
    qc_rows.append(
        {
            "raw_primary_read_mapping_pct_before_coverm_filters": raw_mapped_pct,
            "sample_id": sample.sample_id,
            "site": sample.site,
            "depth_ft": sample.depth_ft,
            "detected_species_clusters": int(present.sum()),
            "sum_catalog_relative_abundance_pct": float(relative_abundance.sum()),
            "unmapped_relative_abundance_pct": unmapped_pct,
            "catalog_recruited_fraction_proxy_pct": (
                100 - unmapped_pct
                if np.isfinite(unmapped_pct)
                else float(relative_abundance.sum())
            ),
            "total_coverm_assigned_read_count": int(parsed["read_count"].sum()),
        }
    )
for metric, values in metric_rows.items():
    frame = pd.DataFrame(values, columns=["sample_id"] + clusters)
    frame.to_csv(
        output_dir / f"sample_by_cluster_{metric}_raw.tsv", sep="\t", index=False
    )
# Apply the breadth cutoff to each metric, keeping the raw tables above.
breadth_matrix = pd.read_csv(
    output_dir / "sample_by_cluster_covered_fraction_raw.tsv", sep="\t"
).set_index("sample_id")
trimmed_mean_matrix = pd.read_csv(
    output_dir / "sample_by_cluster_trimmed_mean_raw.tsv", sep="\t"
).set_index("sample_id")
presence_mask = breadth_matrix >= args.breadth
presence_mask.astype(int).reset_index().to_csv(
    output_dir / "sample_by_cluster_presence.tsv", sep="\t", index=False
)
for metric in ["trimmed_mean", "mean", "relative_abundance", "read_count"]:
    raw_matrix = pd.read_csv(
        output_dir / f"sample_by_cluster_{metric}_raw.tsv", sep="\t"
    ).set_index("sample_id")
    assert raw_matrix.index.equals(presence_mask.index) and raw_matrix.columns.equals(
        presence_mask.columns
    )
    raw_matrix.where(presence_mask, 0).reset_index().to_csv(
        output_dir / f"sample_by_cluster_{metric}_presence_filtered.tsv",
        sep="\t",
        index=False,
    )
# Use filtered trimmed-mean proportions for Bray-Curtis and CLR analyses.
filtered_coverage = trimmed_mean_matrix.where(presence_mask, 0)
totals = filtered_coverage.sum(axis=1)
# Normalize detected coverage within each sample; all-zero samples remain zero.
proportions = filtered_coverage.div(totals.replace(0, np.nan), axis=0).fillna(0)
assert np.allclose(
    proportions.sum(axis=1), np.where(totals > 0, 1, 0)
), "Invalid proportion normalization"
proportions.reset_index().to_csv(
    output_dir / "sample_by_cluster_trimmed_mean_filtered_proportions.tsv",
    sep="\t",
    index=False,
)
# Save mapping and detection counts for each sample.
mapping_qc = pd.DataFrame(qc_rows)
assert len(mapping_qc) == len(samples)
mapping_qc.to_csv(output_dir / "mapping_and_detection_qc.tsv", sep="\t", index=False)
print(
    f"Matrices built: {len(samples)} samples x {len(clusters)} species clusters; presence requires covered fraction >= {args.breadth}; no depth cutoff"
)
