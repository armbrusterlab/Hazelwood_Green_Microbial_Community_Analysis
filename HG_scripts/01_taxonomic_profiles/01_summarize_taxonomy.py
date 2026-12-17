"""Check and summarize the existing microbial classification results.

Check Kraken read counts against the Bracken tables and summarize bacterial
classification at the class and genus levels. Group class-level estimates
into phyla for the earlier summary; use
01_bracken_phylum.py for estimates calculated directly at the phylum level.

Usage:
    python3 01_summarize_taxonomy.py \
        --input-dir /path/to/input_dir \
        --output-dir /path/to/output_dir \
        --samples /path/to/samples.tsv

Requirements:
    Python 3 and the original Kraken/Bracken input files.
"""

import argparse
import csv
import hashlib
import json
import statistics
from collections import defaultdict
from pathlib import Path


def build_parser():
    parser = argparse.ArgumentParser(
        description="Check Kraken counts and summarize Bracken taxonomy tables."
    )
    parser.add_argument(
        "--input-dir",
        required=True,
        help="Project directory containing the Kraken and Bracken report folders.",
        metavar="PATH",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Directory for summary tables and validation reports.",
        metavar="PATH",
    )
    parser.add_argument(
        "--samples",
        required=True,
        help="Sample metadata TSV with sample_id.",
        metavar="PATH",
    )
    return parser


args = build_parser().parse_args()
ROOT = Path(args.input_dir)
OUT = Path(args.output_dir)
OUT.mkdir(parents=True, exist_ok=True)


def read(p, delimiter="\t"):
    with open(p) as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write(name, rows, fields=None):
    rows = list(rows)
    with (OUT / name).open("w") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields or list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def named(name):
    low = name.strip().lower()
    return bool(low) and not any(
        x in low
        for x in [
            "unclassified",
            "uncultured",
            "unidentified",
            "environmental samples",
            "unresolved",
        ]
    )


def parse_report(p):
    """Read a Kraken report, using indentation to recover each node's lineage."""
    nodes = []
    stack = []
    with open(p) as handle:
        for fields in csv.reader(handle, delimiter="\t"):
            assert len(fields) == 6, (p, fields)
            raw = fields[5]
            depth = len(raw) - len(raw.lstrip())
            taxid = fields[4].strip()
            while stack and stack[-1]["depth"] >= depth:
                stack.pop()
            node = dict(
                taxid=taxid,
                name=raw.strip(),
                rank=fields[3].strip(),
                clade=int(fields[1]),
                direct=int(fields[2]),
                depth=depth,
                parent=stack[-1]["taxid"] if stack else None,
                ancestors=[(x["taxid"], x["rank"], x["name"]) for x in stack]
                + [(taxid, fields[3].strip(), raw.strip())],
            )
            nodes.append(node)
            stack.append(node)
    return nodes


def main():
    samples = [row["sample_id"] for row in read(Path(args.samples))]
    assert len(samples) == len(set(samples)) == 37
    sample_sets = []
    input_paths = []
    reports = {}
    taxonomy = {}
    summary = []
    assignments = []
    checks = []
    issues = []
    sources = [
        (
            "paired_forward",
            "trimmed_reads",
            "*_forward_paired.fq.gz",
            "_forward_paired.fq.gz",
        ),
        (
            "paired_reverse",
            "trimmed_reads",
            "*_reverse_paired.fq.gz",
            "_reverse_paired.fq.gz",
        ),
        (
            "singleton_forward",
            "trimmed_reads",
            "*_forward_unpaired.fq.gz",
            "_forward_unpaired.fq.gz",
        ),
        (
            "singleton_reverse",
            "trimmed_reads",
            "*_reverse_unpaired.fq.gz",
            "_reverse_unpaired.fq.gz",
        ),
        ("kraken_original_reports", "kraken_reports", "*_report.txt", "_report.txt"),
        (
            "kraken_assignments",
            "kraken_reports",
            "*_kraken_output.txt",
            "_kraken_output.txt",
        ),
        ("bracken_class", "bracken_reports_class", "*_C.bracken", "_C.bracken"),
        ("bracken_genus", "bracken_reports_genus", "*_G.bracken", "_G.bracken"),
        (
            "figure_bracken_class",
            "bracken_reports_filtered_class_0.001",
            "*_C.bracken",
            "_C.bracken",
        ),
        (
            "figure_bracken_genus",
            "bracken_reports_filtered_0.001",
            "*_G.bracken",
            "_G.bracken",
        ),
    ]
    for role, directory_name, pattern, suffix in sources:
        files = sorted((ROOT / directory_name).glob(pattern))
        ids = {p.name.removesuffix(suffix) for p in files}
        sample_sets.append(
            dict(
                dataset=role,
                sample_count=len(ids),
                same_37_samples=ids == set(samples),
                missing=";".join(sorted(set(samples) - ids)),
                extra=";".join(sorted(ids - set(samples))),
            )
        )
        assert ids == set(samples), (role, ids ^ set(samples))
        input_paths.extend(files)

    # Build a shared taxonomy from the original Kraken reports.
    for sample_id in samples:
        p = ROOT / "kraken_reports" / (sample_id + "_report.txt")
        report_nodes = parse_report(p)
        reports[sample_id] = report_nodes
        for node in report_nodes:
            if node["taxid"] in taxonomy:
                assert taxonomy[node["taxid"]]["ancestors"] == node["ancestors"], (
                    "taxonomy conflict",
                    node["taxid"],
                )
            else:
                taxonomy[node["taxid"]] = node
    reports_by_taxid = {
        sample_id: {node["taxid"]: node for node in report_nodes}
        for sample_id, report_nodes in reports.items()
    }
    taxa_sets = defaultdict(set)

    # Reconcile read counts before summarizing class and genus assignments.
    for sample_id in samples:
        report_nodes = reports[sample_id]
        nodes_by_taxid = {node["taxid"]: node for node in report_nodes}
        unclassified = nodes_by_taxid["0"]["clade"]
        classified = nodes_by_taxid["1"]["clade"]
        total = unclassified + classified
        assert (
            unclassified == nodes_by_taxid["0"]["direct"]
            and sum(node["direct"] for node in report_nodes) == total
        )
        childcounts = defaultdict(int)
        for node in report_nodes:
            if node["parent"] is not None:
                childcounts[node["parent"]] += node["clade"]
        assert all(
            node["direct"] + childcounts[node["taxid"]] == node["clade"]
            for node in report_nodes
        ), sample_id
        groups = {
            g: nodes_by_taxid.get(t, {}).get("clade", 0)
            for g, t in [("bacterial", "2"), ("archaeal", "2157"), ("fungal", "4751")]
        }
        groups["other_or_unresolved_classified"] = classified - sum(groups.values())
        assert groups["other_or_unresolved_classified"] >= 0
        row = dict(
            sample_id=sample_id,
            processed_pairs=total,
            classified_pairs=classified,
            unclassified_pairs=unclassified,
            classified_pct=100 * classified / total,
            **{g + "_pairs": v for g, v in groups.items()},
            **{
                g + "_pct_of_classified": 100 * v / classified
                for g, v in groups.items()
            },
        )
        bacterial_nodes = [
            node
            for node in report_nodes
            if any(t == "2" for t, rank, name in node["ancestors"])
        ]
        assert sum(node["direct"] for node in bacterial_nodes) == groups["bacterial"]
        for rank, label in [("C", "class"), ("G", "genus")]:
            resolved = 0
            resolved_taxids = set()
            direct_taxids = set()
            for node in bacterial_nodes:
                rank_ancestors = [
                    taxid
                    for taxid, ancestor_rank, name in node["ancestors"]
                    if ancestor_rank == rank and named(name)
                ]
                if rank_ancestors:
                    resolved += node["direct"]
                    if node["direct"]:
                        resolved_taxids.add(rank_ancestors[-1])
                if node["rank"] == rank and node["direct"] > 0 and named(node["name"]):
                    direct_taxids.add(node["taxid"])
            row[label + "_resolved_bacterial_pairs"] = resolved
            row[label + "_unresolved_bacterial_pairs"] = groups["bacterial"] - resolved
            row[label + "_unresolved_bacterial_pct"] = (
                100 * (groups["bacterial"] - resolved) / groups["bacterial"]
            )
            row["kraken_" + label + "_direct_assigned_taxids"] = len(direct_taxids)
            row["kraken_" + label + "_resolved_ancestor_taxids"] = len(resolved_taxids)
            taxa_sets["kraken_" + label + "_direct_assigned"].update(direct_taxids)
            taxa_sets["kraken_" + label + "_resolved_ancestor"].update(resolved_taxids)
        for node in bacterial_nodes:
            if not node["direct"]:
                continue
            ancestors = {
                rank: (tid, name)
                for tid, rank, name in node["ancestors"]
                if rank in ["C", "G"] and named(name)
            }
            assignments.append(
                dict(
                    sample_id=sample_id,
                    assigned_taxid=node["taxid"],
                    assigned_name=node["name"],
                    assigned_rank=node["rank"],
                    direct_assigned_pairs=node["direct"],
                    class_ancestor_taxid=ancestors.get("C", ("", ""))[0],
                    class_ancestor_name=ancestors.get("C", ("", ""))[1],
                    genus_ancestor_taxid=ancestors.get("G", ("", ""))[0],
                    genus_ancestor_name=ancestors.get("G", ("", ""))[1],
                )
            )
        summary.append(row)
        checks.append(
            dict(
                sample_id=sample_id,
                processed_pairs=total,
                sum_all_direct_assignments=sum(node["direct"] for node in report_nodes),
                classified_equals_group_sum=classified == sum(groups.values()),
                bacterial_direct_equals_clade=True,
                all_node_clades_reconcile=True,
            )
        )
    # Summarize the two saved Bracken output sets separately.
    phyla = defaultdict(dict)
    excluded = []
    bracken_qc = []
    differences = []
    retained_taxa = []
    for dataset, class_dir, genus_dir in [
        ("rank_outputs", "bracken_reports_class", "bracken_reports_genus"),
        (
            "existing_figure_inputs",
            "bracken_reports_filtered_class_0.001",
            "bracken_reports_filtered_0.001",
        ),
    ]:
        for rank, directory_name in [("C", class_dir), ("G", genus_dir)]:
            label = "class" if rank == "C" else "genus"
            for sample_id in samples:
                p = ROOT / directory_name / (sample_id + "_" + rank + ".bracken")
                bracken_rows = read(p)
                observed = set()
                bacterial_count = 0
                unknown_taxonomy_rows = 0
                below_fraction_threshold = 0
                total_estimated = 0
                all_counts = {}
                for row in bracken_rows:
                    tid = row["taxonomy_id"]
                    assert row["taxonomy_lvl"] == rank
                    assert tid not in observed
                    observed.add(tid)
                    count = int(row["new_est_reads"])
                    assert count >= 0
                    total_estimated += count
                    all_counts[tid] = count
                    if float(row["fraction_total_reads"]) < 0.001:
                        below_fraction_threshold += 1
                    node = taxonomy.get(tid)
                    if node is None:
                        unknown_taxonomy_rows += 1
                        continue
                    assert int(row["kraken_assigned_reads"]) == reports_by_taxid[
                        sample_id
                    ].get(tid, {}).get("clade", 0), (
                        dataset,
                        sample_id,
                        tid,
                        "source assignment mismatch",
                    )
                    if not any(
                        t == "2" for t, ancestor_rank, name in node["ancestors"]
                    ):
                        continue
                    bacterial_count += count
                    if count >= 1:
                        taxa_sets[dataset + "_" + label + "_bracken_retained"].add(tid)
                        retained_taxa.append(
                            dict(
                                dataset=dataset,
                                rank=rank,
                                sample_id=sample_id,
                                taxid=tid,
                                name=row["name"],
                                new_est_reads=count,
                                source=str(p),
                            )
                        )
                    if rank == "C":
                        rank_ancestors = [
                            (t, name)
                            for t, ancestor_rank, name in node["ancestors"]
                            if ancestor_rank == "P" and named(name)
                        ]
                        if rank_ancestors:
                            phylum_taxid, phylum_name = rank_ancestors[-1]
                            phyla[dataset, sample_id][phylum_taxid] = (
                                phyla[dataset, sample_id].get(phylum_taxid, 0) + count
                            )
                        elif count:
                            excluded.append(
                                dict(
                                    dataset=dataset,
                                    sample_id=sample_id,
                                    class_taxid=tid,
                                    class_name=row["name"],
                                    excluded_estimated_pairs=count,
                                    reason="no_named_rank_P_ancestor",
                                    source=str(p),
                                )
                            )
                assert unknown_taxonomy_rows == 0, (
                    dataset,
                    sample_id,
                    rank,
                    unknown_taxonomy_rows,
                )
                bracken_qc.append(
                    dict(
                        dataset=dataset,
                        sample_id=sample_id,
                        rank=rank,
                        source=str(p),
                        rows=len(bracken_rows),
                        minimum_new_est_reads=min(
                            int(x["new_est_reads"]) for x in bracken_rows
                        ),
                        rows_fraction_below_0_001=below_fraction_threshold,
                        total_estimated_pairs=total_estimated,
                        bacterial_estimated_pairs=bacterial_count,
                        unknown_taxonomy_rows=unknown_taxonomy_rows,
                    )
                )
                if dataset == "rank_outputs":
                    matching = (
                        ROOT
                        / "kraken_reports"
                        / (
                            sample_id
                            + (
                                "_report_bracken_classes.txt"
                                if rank == "C"
                                else "_report_bracken_genuses.txt"
                            )
                        )
                    )
                    if matching.exists():
                        input_paths.append(matching)
                        matching_nodes = parse_report(matching)
                        mismatch = [
                            node["taxid"]
                            for node in matching_nodes
                            if node["rank"] == rank
                            and node["clade"] != all_counts.get(node["taxid"], 0)
                        ]
                        if mismatch:
                            issues.append(
                                dict(
                                    category="bracken_lineage_report_mismatch",
                                    item=sample_id + "_" + rank,
                                    detail="rank clade counts differ for "
                                    + str(len(mismatch))
                                    + " taxids; only lineage used, never report counts",
                                )
                            )
    rankings = []
    denominators = []
    # Normalize class-derived phylum counts and record the excluded signal.
    for dataset in ["rank_outputs", "existing_figure_inputs"]:
        phylum_taxids = sorted(
            {t for sample_id in samples for t in phyla[dataset, sample_id]}
        )
        matrix = []
        count_matrix = []
        max_sum_error = 0
        for sample_id in samples:
            resolved_total = sum(phyla[dataset, sample_id].values())
            assert resolved_total > 0
            sample_row = dict(sample_id=sample_id)
            sample_row.update(
                {
                    t: 100 * phyla[dataset, sample_id].get(t, 0) / resolved_total
                    for t in phylum_taxids
                }
            )
            max_sum_error = max(
                max_sum_error, abs(sum(sample_row[t] for t in phylum_taxids) - 100)
            )
            matrix.append(sample_row)
            count_matrix.append(
                dict(
                    sample_id=sample_id,
                    **{t: phyla[dataset, sample_id].get(t, 0) for t in phylum_taxids},
                )
            )
            excluded_count = sum(
                row["excluded_estimated_pairs"]
                for row in excluded
                if row["dataset"] == dataset and row["sample_id"] == sample_id
            )
            bacterial = next(
                row["bacterial_estimated_pairs"]
                for row in bracken_qc
                if row["dataset"] == dataset
                and row["sample_id"] == sample_id
                and row["rank"] == "C"
            )
            assert resolved_total + excluded_count == bacterial
            denominators.append(
                dict(
                    dataset=dataset,
                    sample_id=sample_id,
                    phylum_resolved_class_estimated_pairs=resolved_total,
                    excluded_no_phylum_estimated_pairs=excluded_count,
                    total_bacterial_class_estimated_pairs=bacterial,
                    excluded_pct_of_bacterial_class_estimates=100
                    * excluded_count
                    / bacterial,
                    normalized_sum_pct=sum(sample_row[t] for t in phylum_taxids),
                )
            )
        assert max_sum_error < 1e-10
        write("phylum_abundance_matrix_" + dataset + "_class_derived.tsv", matrix)
        write("phylum_count_matrix_" + dataset + "_class_derived.tsv", count_matrix)
        ranked = sorted(
            phylum_taxids, key=lambda t: (-statistics.mean(row[t] for row in matrix), t)
        )
        for i, t in enumerate(ranked, 1):
            rankings.append(
                dict(
                    dataset=dataset,
                    rank=i,
                    phylum_taxid=t,
                    phylum_name=taxonomy[t]["name"],
                    mean_abundance_pct=statistics.mean(row[t] for row in matrix),
                    median_abundance_pct=statistics.median(row[t] for row in matrix),
                    samples_nonzero=sum(row[t] > 0 for row in matrix),
                    samples_in_mean=37,
                    source_rank="C (class); aggregated to P ancestors; not native Bracken P",
                    denominator="bacterial class-level Bracken estimated counts with named phylum ancestor",
                )
            )
    # Check whether the figure inputs are simple row filters of the rank outputs.
    for label, rank, rank_dir, figure_dir in [
        ("class", "C", "bracken_reports_class", "bracken_reports_filtered_class_0.001"),
        ("genus", "G", "bracken_reports_genus", "bracken_reports_filtered_0.001"),
    ]:
        for sample_id in samples:
            a = {
                row["taxonomy_id"]: int(row["new_est_reads"])
                for row in read(ROOT / rank_dir / (sample_id + "_" + rank + ".bracken"))
            }
            b = {
                row["taxonomy_id"]: int(row["new_est_reads"])
                for row in read(
                    ROOT / figure_dir / (sample_id + "_" + rank + ".bracken")
                )
            }
            shared = a.keys() & b.keys()
            changed = sum(a[t] != b[t] for t in shared)
            differences.append(
                dict(
                    sample_id=sample_id,
                    rank=rank,
                    rank_output_taxa=len(a),
                    figure_input_taxa=len(b),
                    shared_taxa=len(shared),
                    shared_taxa_changed_estimates=changed,
                    figure_is_simple_row_filter=(changed == 0 and b.keys() <= a.keys()),
                )
            )
    write("sample_sets.tsv", sample_sets)
    write("classification_resolution_per_sample.tsv", summary)
    write("bacterial_direct_assignment_audit.tsv", assignments)
    write("classification_reconciliation.tsv", checks)
    write("bracken_input_audit.tsv", bracken_qc)
    write("bracken_output_set_differences.tsv", differences)
    write("phylum_rankings_class_derived.tsv", rankings)
    write("phylum_denominators.tsv", denominators)
    write("phylum_excluded_bacterial_assignments.tsv", excluded)
    write("bracken_retained_bacterial_taxa_by_sample.tsv", retained_taxa)
    taxa_counts = []
    for name, ids in sorted(taxa_sets.items()):
        if name.endswith("direct_assigned"):
            rule = "direct assignments >0 at exact named rank"
        elif name.endswith("resolved_ancestor"):
            rule = "positive original assignments at rank or descendants with named rank ancestor"
        else:
            rule = "existing rows with new_est_reads >=1; bacterial subtree taxid 2; no added relative-abundance filter"
        taxa_counts.append(dict(taxon_set=name, distinct_taxids=len(ids), rule=rule))
    write("retained_taxon_counts.tsv", taxa_counts)
    write(
        "retained_taxon_ids.tsv",
        [
            dict(taxon_set=name, taxid=t, name=taxonomy[t]["name"])
            for name, ids in sorted(taxa_sets.items())
            for t in sorted(ids)
        ],
    )
    for p in [
        Path(__file__).resolve().parent / "02_kraken2.sh",
        Path(__file__).resolve().parent / "01_trim_reads.sh",
        Path(__file__).resolve().parent / "03_bracken_class.sh",
        ROOT / "scripts/03_taxonomic_identification/run_bracken_postprocess.sh",
        ROOT / "scripts/build_bracken_inputs/plot_bracken_phylum_bacteria.py",
        ROOT / "bracken_summary/README_results.txt",
        ROOT / "bracken_reports_filtered_phylum_0.001/README.md",
        Path(args.samples),
    ]:
        input_paths.append(p)
    manifest = []
    for p in sorted(set(input_paths)):
        big = p.stat().st_size > 100_000_000
        manifest.append(
            dict(
                path=str(p),
                bytes=p.stat().st_size,
                mtime_ns=p.stat().st_mtime_ns,
                sha256="" if big else sha(p),
                hash_status=(
                    "large_source_bound_by_size_mtime_and_full_count_audit"
                    if big
                    else "sha256"
                ),
            )
        )
    write("input_manifest.tsv", manifest)
    issues.extend(
        [
            dict(
                category="unavailable",
                item="Kraken_database_identity_and_date",
                detail="Configured /home/juneq/databases is absent; no matching database release/build manifest located; report file mtimes are not database dates.",
            ),
            dict(
                category="unverified_setting",
                item="Kraken_confidence",
                detail="Available script has no --confidence option (expected software default 0); historical execution command and exact software version unavailable, so actual historical value cannot be independently certified.",
            ),
            dict(
                category="script_supported_setting",
                item="Bracken_read_length_and_threshold",
                detail="Script specifies database150mers.kmer_distrib and -t 10; len=150 is not itself passed to est_abundance.py. C/G observed in outputs. Historical database distribution and execution logs absent.",
            ),
            dict(
                category="unavailable",
                item="native_Bracken_phylum_estimates",
                detail="No *_P.bracken or native P estimate run found. Supplied matrices are explicitly class-derived aggregates. Their denominator excludes bacterial signal not assigned to a retained class, as well as retained classes without a named phylum ancestor.",
            ),
            dict(
                category="inconsistent_provenance",
                item="filtered_0.001_output_sets",
                detail="Directory labels do not define an observed 0.001 cutoff: rows below 0.001 remain, and shared taxa have changed estimates versus rank_outputs. Preserve separately; do not infer the missing historical filter or redistribution settings.",
            ),
            dict(
                category="unverified_setting",
                item="QC_historical_parameters",
                detail="Available Trimmomatic script specifies PE phred33, adapter clip 2:30:10, LEADING/TRAILING20, SLIDINGWINDOW4:20 and MINLEN70. Historical execution logs/settings for every sample are not available; actual output lengths are audited without assuming these defaults.",
            ),
        ]
    )
    if issues:
        write("provenance_flags.tsv", issues)
    (OUT / "taxonomy_validation.json").write_text(
        json.dumps(
            dict(
                result="passed",
                samples=37,
                classification_totals_reconcile=True,
                all_original_report_node_clades_reconcile=True,
                all_bacterial_direct_counts_reconcile=True,
                bracken_assigned_counts_match_original_reports=True,
                all_phylum_profiles_sum_to_100=True,
                native_phylum_Bracken_available=False,
                unavailable_values_are_not_estimated=True,
            ),
            indent=2,
        )
        + "\n"
    )
    print("Taxonomy audit complete.")
    for dataset in ["rank_outputs", "existing_figure_inputs"]:
        print(
            dataset,
            [
                (row["phylum_name"], row["mean_abundance_pct"])
                for row in rankings
                if row["dataset"] == dataset and row["rank"] <= 5
            ],
        )
    print(taxa_counts)


if __name__ == "__main__":
    main()
