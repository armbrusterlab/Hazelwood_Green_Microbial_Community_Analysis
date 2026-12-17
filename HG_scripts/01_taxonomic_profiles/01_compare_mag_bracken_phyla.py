"""Compare bacterial composition from recovered genomes and classified reads.

Match MAG phylum assignments to the Kraken taxonomy snapshot, then compare
coverage-weighted MAG profiles with Bracken estimates. Report changes from
the previous assignments and track coverage excluded from the comparison.

Usage:
    python3 01_compare_mag_bracken_phyla.py \
        --project-dir /path/to/project_dir \
        --output-dir /path/to/output_dir \
        --previous-comparison-dir /path/to/previous_comparison_dir \
        --catalog-output-dir /path/to/catalog_output_dir \
        --official-taxonomy-dir /path/to/official_taxonomy_dir \
        --bracken-dir /path/to/bracken_dir \
        --kraken-taxonomy /path/to/kraken_taxonomy.tsv \
        --catalog-run-dir /path/to/catalog_run_dir \
        --figure-input-dir /path/to/figure_input_dir

Requirements:
    Python 3, NumPy, Matplotlib, Poppler, the input files selected by the arguments, and
    the companion plotting script plot_comparison.py.
"""

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import statistics
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path


def build_parser():
    parser = argparse.ArgumentParser(
        description="Compare bacterial phylum profiles from MAGs and Bracken."
    )
    parser.add_argument(
        "--project-dir",
        required=True,
        help="Root of the original input project.",
        metavar="PATH",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Working directory with taxonomy evidence and runs; also receives results.",
        metavar="PATH",
    )
    parser.add_argument(
        "--previous-comparison-dir",
        required=True,
        help="Previous taxonomy crosswalk and sample_order.tsv.",
        metavar="PATH",
    )
    parser.add_argument(
        "--catalog-output-dir",
        required=True,
        help="Catalog results containing 03_catalog and 05_matrices.",
        metavar="PATH",
    )
    parser.add_argument(
        "--official-taxonomy-dir",
        required=True,
        help="Previous official comparison tables for coverage and Bray-Curtis distances.",
        metavar="PATH",
    )
    parser.add_argument(
        "--bracken-dir",
        required=True,
        help="Directory containing phylum_estimated_count_matrix.tsv.",
        metavar="PATH",
    )
    parser.add_argument(
        "--kraken-taxonomy",
        required=True,
        help="Taxonomy file from the original Kraken database snapshot.",
        metavar="PATH",
    )
    parser.add_argument(
        "--plot-script",
        default=str(Path(__file__).with_name("plot_comparison.py")),
        help="Path to the comparison plotting module.",
        metavar="PATH",
    )
    parser.add_argument(
        "--catalog-run-dir",
        required=True,
        help="Global catalog run used by the plotting module.",
        metavar="PATH",
    )
    parser.add_argument(
        "--figure-input-dir",
        required=True,
        help="Saved sample order and phylum color mapping tables.",
        metavar="PATH",
    )
    return parser


args = build_parser().parse_args()
CONFIG_KRAKEN_TAXONOMY = args.kraken_taxonomy
ROOT = Path(args.project_dir)
OUT = Path(args.output_dir)
OUT.mkdir(parents=True, exist_ok=True)
PREVIOUS_COMPARISON = Path(args.previous_comparison_dir)
CATALOG_DIR = Path(args.catalog_output_dir)
PREVIOUS_OFFICIAL = Path(args.official_taxonomy_dir)
BRACKEN_DIR = Path(args.bracken_dir)
SOURCES = {}


def sha(p):
    digest = hashlib.sha256()
    with p.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1048576), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source(p):
    """Record the checksum and file metadata the first time an input is read."""
    p = Path(p)
    if p not in SOURCES:
        SOURCES[p] = (sha(p), p.stat().st_size, p.stat().st_mtime_ns)
    return p


def read(p):
    with source(p).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(name, rows):
    rows = list(rows)
    with (OUT / name).open("w") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def matrix(name, data, samples, keys):
    write(
        name,
        [
            dict(sample_id=sample_id, **{k: data[sample_id].get(k, 0) for k in keys})
            for sample_id in samples
        ],
    )


def phylum(lineage):
    return next((v[3:] for v in lineage.split(";") if v.startswith("p__")), "")


def normalize(data, samples, keys):
    """Convert counts or coverage to percentages within each sample."""
    result = {}
    for sample_id in samples:
        total = sum(data[sample_id].values())
        assert total > 0, sample_id
        result[sample_id] = {k: 100 * data[sample_id].get(k, 0) / total for k in keys}
        assert math.isclose(sum(result[sample_id].values()), 100, abs_tol=1e-9)
    return result


def main():
    previous_assignments = {
        row["species_cluster_id"]: row
        for row in read(PREVIOUS_COMPARISON / "representative_taxonomy_crosswalk.tsv")
    }
    catalog_taxonomy = {
        row["species_cluster_id"]: row
        for row in read(CATALOG_DIR / "03_catalog/species_cluster_gtdb_taxonomy.tsv")
    }
    bacterial_clusters = {
        cluster_id
        for cluster_id, row in catalog_taxonomy.items()
        if row["classification"].startswith("d__Bacteria")
    }
    assert 357 <= len(bacterial_clusters) <= 359
    snapshot = {}
    taxids_by_name = defaultdict(list)
    for line in source(Path(CONFIG_KRAKEN_TAXONOMY)).open():
        fields = [field.strip() for field in line.split("|")]
        snapshot[fields[0]] = dict(parent=fields[1], rank=fields[2], name=fields[4])
        if fields[2] == "P":
            taxids_by_name[fields[4]].append(fields[0])
    # Review the seven NCBI phylum records for the ten previously unmatched MAGs.
    evidence_ids = {
        "Candidatus Sumerlaeota": "200295",
        "Candidatus Curtissbacteria": "1752717",
        "Candidatus Azambacteria": "1752741",
        "Candidatus Methylomirabilota": "640293",
        "candidate division WWE3": "422282",
        "Candidatus Levyibacteriota": "1752719",
        "Candidatus Daviesbacteria": "1752718",
    }
    records = {
        row.findtext("TaxId"): row
        for row in ET.parse(source(OUT / "taxonomy_evidence/seven_phylum_records.xml"))
        .getroot()
        .findall("Taxon")
    }
    alias_audit = []
    by_name = {}
    for name, tid in evidence_ids.items():
        rec = records[tid]
        assert rec.findtext("Rank") == "phylum"
        aliases = [
            x.text
            for x in rec.findall("OtherNames/Synonym")
            + rec.findall("OtherNames/EquivalentName")
            + rec.findall("OtherNames/CommonName")
            if x.text
        ]
        # Some historical Candidatus names appear in quotes within synonym authorities.
        for x in list(aliases):
            if x.startswith('"') and '"' in x[1:]:
                aliases.append(x.split('"')[1])
        aliases = sorted(set(aliases + [rec.findtext("ScientificName")]))
        same_id = tid in snapshot and snapshot[tid]["rank"] == "P"
        alias_hits = [
            (alias, t) for alias in aliases for t in taxids_by_name.get(alias, [])
        ]
        entry = dict(
            r226_phylum_name=name,
            NCBI_taxid=tid,
            current_scientific_name=rec.findtext("ScientificName"),
            current_rank=rec.findtext("Rank"),
            current_parent_taxid=rec.findtext("ParentTaxId"),
            current_lineage=rec.findtext("Lineage"),
            documented_synonyms_and_equivalent_names="; ".join(aliases),
            NCBI_record_create_date=rec.findtext("CreateDate", ""),
            NCBI_record_update_date=rec.findtext("UpdateDate", ""),
            same_taxid_in_original_Kraken_snapshot=tid in snapshot,
            snapshot_name=snapshot.get(tid, {}).get("name", ""),
            snapshot_rank=snapshot.get(tid, {}).get("rank", ""),
            documented_alias_hits_in_snapshot=json.dumps(alias_hits),
            accepted_snapshot_phylum_taxid=tid if same_id else "",
            decision=(
                "same_taxid_phylum"
                if same_id
                else "not_represented_in_original_Kraken_taxonomy; no forced replacement"
            ),
            historical_evidence="r226 metadata label versus current NCBI taxid and documented synonyms; exact date of name/parent change not established",
            source_URL=f"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id={tid}&mode=Info",
        )
        alias_audit.append(entry)
        by_name[name] = entry
    write("seven_phylum_taxid_synonym_audit.tsv", alias_audit)
    official = {}
    for name in ["independent", "coassembly", "coassembly_GP1", "direct_two"]:
        official[name] = {
            row["Genome ID"]: row
            for row in read(OUT / "runs" / name / "ncbi_majority_vote.tsv")
        }
    assignments = []
    phylum_by_cluster = {}
    conflicts = set()
    for cluster_id in sorted(bacterial_clusters):
        row = catalog_taxonomy[cluster_id]
        if cluster_id in {"SPC0037", "SPC0071"}:
            name = "direct_two"
        elif "site_independent" in row["gtdb_summary_file"]:
            name = "independent"
        elif "final_catalog_GP1" in row["gtdb_summary_file"]:
            name = "coassembly_GP1"
        else:
            name = "coassembly"
        assert row["user_genome"] in official[name], (
            cluster_id,
            "missing official conversion",
        )
        official_assignment = official[name][row["user_genome"]]
        assert official_assignment["GTDB classification"] == row["classification"]
        label = phylum(official_assignment["Majority vote NCBI classification"])
        previous = previous_assignments[cluster_id]
        ids = taxids_by_name.get(label, [])
        method = "exact_phylum_scientific_name"
        if (
            not ids
            and label in by_name
            and by_name[label]["accepted_snapshot_phylum_taxid"]
        ):
            ids = [by_name[label]["accepted_snapshot_phylum_taxid"]]
            method = "documented_NCBI_synonym_and_same_taxid"
        if len(ids) > 1:
            raise AssertionError((label, ids, "ambiguous scientific name"))
        if ids:
            phylum_by_cluster[cluster_id] = ids[0]
        previous_name = previous["ncbi_phylum_name"] or previous["candidate_phylum"]
        if label and label == previous_name:
            relation = "agreement"
        elif (
            label
            and previous_name
            and previous["crosswalk_status"] == "supported_projection"
        ):
            relation = "conflict"
        elif label and previous_name:
            relation = "different_from_previous_candidate"
        elif label:
            relation = "newly_named"
        else:
            relation = "official_phylum_unresolved"
        if relation == "conflict":
            conflicts.add(cluster_id)

        if cluster_id in {"SPC0037", "SPC0071"}:
            scope = "new_direct_classification"
        elif previous["crosswalk_status"] == "supported_projection":
            scope = "previously_supported_285"
        elif previous["crosswalk_status"] == "unresolved_lineage_correspondence":
            scope = "previously_unresolved_62"
        else:
            scope = "previously_snapshot_absent_10"
        assignments.append(
            dict(
                species_cluster_id=cluster_id,
                representative_mag_id=row["representative_mag_id"],
                source_GTDBTk_run=name,
                user_genome=row["user_genome"],
                GTDB_classification=row["classification"],
                previous_status=previous["crosswalk_status"],
                previous_phylum_name=previous["ncbi_phylum_name"],
                previous_candidate_phylum=previous["candidate_phylum"],
                previous_snapshot_phylum_taxid=previous["ncbi_phylum_taxid"],
                priority_group=scope,
                official_NCBI_classification=official_assignment[
                    "Majority vote NCBI classification"
                ],
                official_NCBI_phylum=label,
                comparison_with_previous=relation,
                revised_snapshot_phylum_taxid=ids[0] if ids else "",
                revised_snapshot_phylum_name=snapshot[ids[0]]["name"] if ids else "",
                revised_status=(
                    "supported_official_and_snapshot_compatible"
                    if ids
                    else (
                        "official_phylum_unresolved"
                        if not label
                        else "official_named_phylum_absent_from_original_snapshot"
                    )
                ),
                snapshot_mapping_evidence=(
                    method
                    if ids
                    else "no supported original-snapshot phylum correspondence"
                ),
                source_output=str(OUT / "runs" / name / "ncbi_majority_vote.tsv"),
            )
        )
    write("revised_assignments_all_359.tsv", assignments)
    write(
        "priority_62_previous_unresolved.tsv",
        [
            row
            for row in assignments
            if row["priority_group"] == "previously_unresolved_62"
        ],
    )
    write(
        "previous_ten_snapshot_absent_review.tsv",
        [
            dict(
                **row,
                **{
                    "taxid_audit_" + k: v
                    for k, v in by_name[
                        previous_assignments[row["species_cluster_id"]][
                            "candidate_phylum"
                        ]
                    ].items()
                },
            )
            for row in assignments
            if row["priority_group"] == "previously_snapshot_absent_10"
        ],
    )
    write(
        "conflicting_phylum_assignments.tsv",
        [row for row in assignments if row["species_cluster_id"] in conflicts],
    )
    summary_groups = []
    for scope in [
        "all_revised_bacterial",
        "previously_supported_285",
        "previously_unresolved_62",
        "previously_snapshot_absent_10",
        "new_direct_classification",
    ]:
        rows = (
            assignments
            if scope == "all_revised_bacterial"
            else [row for row in assignments if row["priority_group"] == scope]
        )
        summary_groups.append(
            dict(
                group=scope,
                MAGs=len(rows),
                official_named_phylum=sum(
                    bool(row["official_NCBI_phylum"]) for row in rows
                ),
                official_phylum_unresolved=sum(
                    not row["official_NCBI_phylum"] for row in rows
                ),
                revised_snapshot_compatible=sum(
                    bool(row["revised_snapshot_phylum_taxid"]) for row in rows
                ),
                official_named_but_snapshot_absent=sum(
                    bool(row["official_NCBI_phylum"])
                    and not row["revised_snapshot_phylum_taxid"]
                    for row in rows
                ),
                agreements_with_previous_named_or_candidate=sum(
                    row["comparison_with_previous"] == "agreement" for row in rows
                ),
                conflicts_with_previous_supported=sum(
                    row["comparison_with_previous"] == "conflict" for row in rows
                ),
            )
        )
    write("assignment_comparison_summary.tsv", summary_groups)
    sample_metadata = read(PREVIOUS_COMPARISON / "sample_order.tsv")
    samples = [row["sample_id"] for row in sample_metadata]
    assert len(samples) == 37
    coverage_rows = read(
        CATALOG_DIR / "05_matrices/sample_by_cluster_trimmed_mean_presence_filtered.tsv"
    )
    weights = {
        row["sample_id"]: {
            cluster_id: float(row[cluster_id]) for cluster_id in bacterial_clusters
        }
        for row in coverage_rows
    }
    assert set(weights) == set(samples)
    mask = {
        row["sample_id"]: row
        for row in read(CATALOG_DIR / "05_matrices/sample_by_cluster_presence.tsv")
    }
    for sample_id in samples:
        for cluster_id in bacterial_clusters:
            assert (
                weights[sample_id][cluster_id] == 0
                or int(mask[sample_id][cluster_id]) == 1
            )
    bracken_counts = {
        row["sample_id"]: {t: int(v) for t, v in row.items() if t != "sample_id"}
        for row in read(BRACKEN_DIR / "phylum_estimated_count_matrix.tsv")
    }
    assert set(bracken_counts) == set(samples)
    keys = sorted(
        set(phylum_by_cluster.values()) | set(next(iter(bracken_counts.values()))),
        key=lambda t: snapshot[t]["name"],
    )
    labels = [snapshot[t]["name"] for t in keys]
    names = {t: snapshot[t]["name"] for t in keys}
    projected = {
        sample_id: {
            t: sum(
                weights[sample_id][c]
                for c in bacterial_clusters
                if phylum_by_cluster.get(c) == t
            )
            for t in keys
        }
        for sample_id in samples
    }
    mag_percent = normalize(projected, samples, keys)
    bracken_percent = normalize(bracken_counts, samples, keys)
    heldout = {
        sample_id: {
            t: sum(
                weights[sample_id][c]
                for c in bacterial_clusters
                if c not in conflicts and phylum_by_cluster.get(c) == t
            )
            for t in keys
        }
        for sample_id in samples
    }
    conflicts_unresolved_percent = normalize(heldout, samples, keys)
    previous_coverage = {
        row["sample_id"]: row
        for row in read(PREVIOUS_OFFICIAL / "per_sample_unresolved_coverage.tsv")
    }
    previous_distances = {
        row["sample_id"]: row
        for row in read(
            PREVIOUS_OFFICIAL / "per_sample_Bray_Curtis_revised_and_bounds.tsv"
        )
    }
    assignments_by_cluster = {row["species_cluster_id"]: row for row in assignments}
    coverage = []
    contributors = []
    distances = []
    full_bacterial_percent = {}
    all_phylum_percent = {}
    full_ncbi_keys = sorted(
        {
            row["official_NCBI_phylum"]
            for row in assignments
            if row["official_NCBI_phylum"]
        }
    ) + ["Unresolved_NCBI_phylum"]
    for sample_id in samples:
        total = sum(weights[sample_id].values())
        known = sum(projected[sample_id].values())
        unresolved = sum(
            weights[sample_id][c]
            for c in bacterial_clusters
            if not assignments_by_cluster[c]["official_NCBI_phylum"]
        )
        absent = sum(
            weights[sample_id][c]
            for c in bacterial_clusters
            if assignments_by_cluster[c]["official_NCBI_phylum"]
            and c not in phylum_by_cluster
        )
        excluded = total - known
        assert math.isclose(unresolved + absent, excluded, abs_tol=1e-7)
        coverage.append(
            dict(
                sample_id=sample_id,
                all_detected_bacterial_trimmed_mean_coverage=total,
                snapshot_compatible_coverage=known,
                official_unresolved_phylum_coverage=unresolved,
                official_named_but_snapshot_absent_coverage=absent,
                total_excluded_coverage=excluded,
                official_unresolved_phylum_pct=100 * unresolved / total,
                official_named_but_snapshot_absent_pct=100 * absent / total,
                total_excluded_pct=100 * excluded / total,
                retained_for_comparison_pct=100 * known / total,
                previous_excluded_pct=float(
                    previous_coverage[sample_id]["total_excluded_pct"]
                ),
                excluded_pct_change=100 * excluded / total
                - float(previous_coverage[sample_id]["total_excluded_pct"]),
                conflicting_assignment_coverage_pct=100
                * sum(weights[sample_id][c] for c in conflicts)
                / total,
            )
        )
        sample_contributors = []
        for cluster_id in bacterial_clusters:
            if weights[sample_id][cluster_id] <= 0 or cluster_id in phylum_by_cluster:
                continue
            row = assignments_by_cluster[cluster_id]
            sample_contributors.append(
                dict(
                    sample_id=sample_id,
                    species_cluster_id=cluster_id,
                    trimmed_mean_coverage=weights[sample_id][cluster_id],
                    pct_of_all_bacterial_coverage=100
                    * weights[sample_id][cluster_id]
                    / total,
                    pct_of_excluded_coverage=(
                        100 * weights[sample_id][cluster_id] / excluded
                        if excluded
                        else 0
                    ),
                    GTDB_phylum=previous_assignments[cluster_id]["gtdb_phylum"],
                    official_NCBI_phylum=row["official_NCBI_phylum"],
                    exclusion_reason=row["revised_status"],
                    previous_status=row["previous_status"],
                )
            )
        sample_contributors.sort(key=lambda row: -row["trimmed_mean_coverage"])
        for i, row in enumerate(sample_contributors, 1):
            contributors.append(dict(rank_within_sample=i, **row))
        distance = (
            sum(
                abs(mag_percent[sample_id][t] - bracken_percent[sample_id][t])
                for t in keys
            )
            / 200
        )
        known_proportions = {t: projected[sample_id][t] / total for t in keys}
        lower = sum(
            max(known_proportions[t] - bracken_percent[sample_id][t] / 100, 0)
            for t in keys
        )
        upper = 1 - sum(
            min(known_proportions[t], bracken_percent[sample_id][t] / 100) for t in keys
        )
        assert -1e-12 <= lower <= upper + 1e-12 <= 1 + 1e-12
        distances.append(
            dict(
                sample_id=sample_id,
                revised_conditional_Bray_Curtis=distance,
                previous_conditional_Bray_Curtis=float(
                    previous_distances[sample_id]["revised_conditional_Bray_Curtis"]
                ),
                change=distance
                - float(
                    previous_distances[sample_id]["revised_conditional_Bray_Curtis"]
                ),
                full_bacterial_Bray_Curtis_lower_bound=lower,
                full_bacterial_Bray_Curtis_upper_bound=upper,
                conflicts_held_unresolved_conditional_Bray_Curtis=sum(
                    abs(
                        conflicts_unresolved_percent[sample_id][t]
                        - bracken_percent[sample_id][t]
                    )
                    for t in keys
                )
                / 200,
            )
        )
        full_bacterial_percent[sample_id] = {
            names[t]: 100 * known_proportions[t] for t in keys
        }
        full_bacterial_percent[sample_id]["Unresolved_NCBI_phylum"] = (
            100 * unresolved / total
        )
        full_bacterial_percent[sample_id][
            "Named_phylum_absent_from_Kraken_database"
        ] = (100 * absent / total)
        all_phylum_percent[sample_id] = {
            p: 100
            * sum(
                weights[sample_id][c]
                for c in bacterial_clusters
                if (
                    assignments_by_cluster[c]["official_NCBI_phylum"]
                    or "Unresolved_NCBI_phylum"
                )
                == p
            )
            / total
            for p in full_ncbi_keys
        }
        assert math.isclose(
            sum(full_bacterial_percent[sample_id].values()), 100, abs_tol=1e-9
        ) and math.isclose(
            sum(all_phylum_percent[sample_id].values()), 100, abs_tol=1e-9
        )
    write("per_sample_unresolved_coverage.tsv", coverage)
    write("excluded_MAG_coverage_contributors_all_samples.tsv", contributors)
    write(
        "GP6_30A_meta_S161_excluded_MAGs.tsv",
        [row for row in contributors if row["sample_id"] == "GP6_30A_meta_S161"],
    )
    write("per_sample_Bray_Curtis_revised_and_bounds.tsv", distances)
    for stem, data in [
        ("MAG_revised_aligned_percent", mag_percent),
        ("Bracken_aligned_percent", bracken_percent),
        ("MAG_conflicts_held_unresolved_percent", conflicts_unresolved_percent),
    ]:
        matrix(stem + "_taxid.tsv", data, samples, keys)
        matrix(
            stem + ".tsv",
            {
                sample_id: {names[t]: data[sample_id][t] for t in keys}
                for sample_id in samples
            },
            samples,
            labels,
        )
    matrix(
        "MAG_full_bacterial_percent_with_unresolved.tsv",
        full_bacterial_percent,
        samples,
        labels + ["Unresolved_NCBI_phylum", "Named_phylum_absent_from_Kraken_database"],
    )
    matrix(
        "MAG_all_official_NCBI_phyla_percent.tsv",
        all_phylum_percent,
        samples,
        full_ncbi_keys,
    )
    stats = []
    for t in keys:
        a = [mag_percent[sample_id][t] for sample_id in samples]
        b = [bracken_percent[sample_id][t] for sample_id in samples]
        stats.append(
            dict(
                phylum_taxid=t,
                phylum=names[t],
                MAG_mean_abundance_pct=statistics.mean(a),
                Bracken_mean_abundance_pct=statistics.mean(b),
                mean_paired_MAG_minus_Bracken_percentage_points=statistics.mean(
                    x - y for x, y in zip(a, b)
                ),
                shared_detection_samples=sum(x > 0 and y > 0 for x, y in zip(a, b)),
                MAG_only_detection_samples=sum(x > 0 and y == 0 for x, y in zip(a, b)),
                Bracken_only_detection_samples=sum(
                    x == 0 and y > 0 for x, y in zip(a, b)
                ),
                neither_detected_samples=sum(x == 0 and y == 0 for x, y in zip(a, b)),
                samples_in_mean=37,
            )
        )
    stats.sort(
        key=lambda row: -(
            row["MAG_mean_abundance_pct"] + row["Bracken_mean_abundance_pct"]
        )
    )
    write("phylum_comparison_revised.tsv", stats)
    # Use the saved paired-bar layout and phylum colors for this comparison.
    spec = importlib.util.spec_from_file_location(
        "previous_plot", Path(args.plot_script)
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    args.plot_png = str(OUT / "paired_MAG_Bracken_bacterial_phyla_top20.png")
    module.configure(args)
    module.OUT = OUT
    module.plot_comparison(
        mag_percent, bracken_percent, keys, names, stats, sample_metadata
    )
    # Average excluded MAG coverage over all samples, including zero detections.
    excluded_cluster_summary = []
    for cluster_id in sorted(bacterial_clusters - phylum_by_cluster.keys()):
        excluded_cluster_summary.append(
            dict(
                species_cluster_id=cluster_id,
                official_NCBI_phylum=assignments_by_cluster[cluster_id][
                    "official_NCBI_phylum"
                ],
                reason=assignments_by_cluster[cluster_id]["revised_status"],
                mean_pct_of_bacterial_MAG_coverage=statistics.mean(
                    100
                    * weights[sample_id][cluster_id]
                    / sum(weights[sample_id].values())
                    for sample_id in samples
                ),
                samples_detected=sum(
                    weights[sample_id][cluster_id] > 0 for sample_id in samples
                ),
            )
        )
    excluded_cluster_summary.sort(
        key=lambda row: -row["mean_pct_of_bacterial_MAG_coverage"]
    )
    write("excluded_MAGs_ranked_across_37_samples.tsv", excluded_cluster_summary)
    summary = dict(
        samples=37,
        bacterial_representatives=len(bacterial_clusters),
        comparison_groups=summary_groups,
        conflicts=sorted(conflicts),
        revised_snapshot_compatible_MAGs=len(phylum_by_cluster),
        official_named_phylum_MAGs=sum(
            bool(row["official_NCBI_phylum"]) for row in assignments
        ),
        Bray_Curtis_mean=statistics.mean(
            row["revised_conditional_Bray_Curtis"] for row in distances
        ),
        Bray_Curtis_median=statistics.median(
            row["revised_conditional_Bray_Curtis"] for row in distances
        ),
        Bray_Curtis_min=min(
            row["revised_conditional_Bray_Curtis"] for row in distances
        ),
        Bray_Curtis_max=max(
            row["revised_conditional_Bray_Curtis"] for row in distances
        ),
        mean_full_bacterial_Bray_Curtis_lower_bound=statistics.mean(
            row["full_bacterial_Bray_Curtis_lower_bound"] for row in distances
        ),
        mean_full_bacterial_Bray_Curtis_upper_bound=statistics.mean(
            row["full_bacterial_Bray_Curtis_upper_bound"] for row in distances
        ),
        mean_excluded_bacterial_coverage_pct=statistics.mean(
            row["total_excluded_pct"] for row in coverage
        ),
        GP6_30A=next(
            row for row in coverage if row["sample_id"] == "GP6_30A_meta_S161"
        ),
        conflicts_held_unresolved_mean_Bray_Curtis=statistics.mean(
            row["conflicts_held_unresolved_conditional_Bray_Curtis"]
            for row in distances
        ),
    )
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    for p, (h, n, t) in SOURCES.items():
        assert sha(p) == h and p.stat().st_size == n and p.stat().st_mtime_ns == t, p
    write(
        "analysis_source_manifest.tsv",
        [
            dict(
                path=str(p),
                sha256=h,
                bytes=n,
                mtime_ns=t,
                unchanged_after_analysis=True,
            )
            for p, (h, n, t) in sorted(SOURCES.items())
        ],
    )
    (OUT / "validation.json").write_text(
        json.dumps(
            dict(
                result="passed",
                all_revised_bacterial_MAGs_linked_to_actual_official_outputs=True,
                GTDB_classifications_match_original_summary=True,
                all_37_samples_present=True,
                all_profiles_sum_to_100=True,
                official_unresolved_plus_database_absent_coverage_reconciles=True,
                normalized_profiles_and_bounds_use_established_trimmed_mean_coverage_and_breadth_mask=True,
                no_old_crosswalk_fallback_used=True,
                old_files_unchanged=True,
                conflicts_preserved_and_sensitivity_saved=True,
            ),
            indent=2,
        )
        + "\n"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
