"""Check and summarize the existing microbial classification results.

Checks that saved Kraken read counts agree with the Bracken abundance tables.
Summarizes which microbial groups occur in each sample and how common they are.
Also groups class-level estimates into phyla for an earlier summary; use
01_bracken_phylum.py for estimates calculated directly at the phylum level.

Usage:
    python3 01_summarize_taxonomy.py \
        --input-dir /path/to/input_dir \
        --output-dir /path/to/output_dir \
        --samples /path/to/samples.tsv

Requirements:
    Python 3 and the original Kraken/Bracken input files.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Check and summarize the existing microbial classification results.')
    parser.add_argument("--input-dir", required=True, help='Directory containing the original input files and their recorded relative names.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--samples", required=True, help='Samples path.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: external resources and original input/output locations.



from pathlib import Path
from collections import defaultdict, Counter
import csv
import json
import hashlib
import statistics
import math

ROOT = _hg_Path(_cli.input_dir)
OUT = _hg_Path(_cli.output_dir)
OUT.mkdir(parents=True, exist_ok=True)


def read(p, delimiter="\t"):
    with open(p) as h:
        return list(csv.DictReader(h, delimiter=delimiter))


def write(name, rows, fields=None):
    rows = list(rows)
    with (OUT / name).open("w") as h:
        w = csv.DictWriter(
            h, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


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
    nodes = []
    stack = []
    with open(p) as h:
        for a in csv.reader(h, delimiter="\t"):
            assert len(a) == 6, (p, a)
            raw = a[5]
            depth = len(raw) - len(raw.lstrip())
            taxid = a[4].strip()
            while stack and stack[-1]["depth"] >= depth:
                stack.pop()
            n = dict(
                taxid=taxid,
                name=raw.strip(),
                rank=a[3].strip(),
                clade=int(a[1]),
                direct=int(a[2]),
                depth=depth,
                parent=stack[-1]["taxid"] if stack else None,
                ancestors=[(x["taxid"], x["rank"], x["name"]) for x in stack]
                + [(taxid, a[3].strip(), raw.strip())],
            )
            nodes.append(n)
            stack.append(n)
    return nodes


def main():
    samples = [
        r["sample_id"]
        for r in read(
            _hg_Path(_cli.samples)
        )
    ]
    assert len(samples) == len(set(samples)) == 37
    sets = []
    paths = []
    reports = {}
    taxmap = {}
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
    for role, d, pattern, suffix in sources:
        files = sorted((ROOT / d).glob(pattern))
        ids = {p.name.removesuffix(suffix) for p in files}
        sets.append(
            dict(
                dataset=role,
                sample_count=len(ids),
                same_37_samples=ids == set(samples),
                missing=";".join(sorted(set(samples) - ids)),
                extra=";".join(sorted(ids - set(samples))),
            )
        )
        assert ids == set(samples), (role, ids ^ set(samples))
        paths.extend(files)
    for s in samples:
        p = ROOT / "kraken_reports" / (s + "_report.txt")
        ns = parse_report(p)
        reports[s] = ns
        for n in ns:
            if n["taxid"] in taxmap:
                assert taxmap[n["taxid"]]["ancestors"] == n["ancestors"], (
                    "taxonomy conflict",
                    n["taxid"],
                )
            else:
                taxmap[n["taxid"]] = n
    reports_by_taxid = {s: {n["taxid"]: n for n in ns} for s, ns in reports.items()}
    taxa_sets = defaultdict(set)
    for s in samples:
        ns = reports[s]
        by = {n["taxid"]: n for n in ns}
        u = by["0"]["clade"]
        classified = by["1"]["clade"]
        total = u + classified
        assert u == by["0"]["direct"] and sum(n["direct"] for n in ns) == total
        childcounts = defaultdict(int)
        for n in ns:
            if n["parent"] is not None:
                childcounts[n["parent"]] += n["clade"]
        assert all(n["direct"] + childcounts[n["taxid"]] == n["clade"] for n in ns), s
        groups = {
            g: by.get(t, {}).get("clade", 0)
            for g, t in [("bacterial", "2"), ("archaeal", "2157"), ("fungal", "4751")]
        }
        groups["other_or_unresolved_classified"] = classified - sum(groups.values())
        assert groups["other_or_unresolved_classified"] >= 0
        r = dict(
            sample_id=s,
            processed_pairs=total,
            classified_pairs=classified,
            unclassified_pairs=u,
            classified_pct=100 * classified / total,
            **{g + "_pairs": v for g, v in groups.items()},
            **{
                g + "_pct_of_classified": 100 * v / classified
                for g, v in groups.items()
            },
        )
        bs = [n for n in ns if any(t == "2" for t, rank, name in n["ancestors"])]
        assert sum(n["direct"] for n in bs) == groups["bacterial"]
        for rank, label in [("C", "class"), ("G", "genus")]:
            resolved = 0
            resolved_taxids = set()
            direct_taxids = set()
            for n in bs:
                anc = [
                    t for t, rr, name in n["ancestors"] if rr == rank and named(name)
                ]
                if anc:
                    resolved += n["direct"]
                    if n["direct"]:
                        resolved_taxids.add(anc[-1])
                if n["rank"] == rank and n["direct"] > 0 and named(n["name"]):
                    direct_taxids.add(n["taxid"])
            r[label + "_resolved_bacterial_pairs"] = resolved
            r[label + "_unresolved_bacterial_pairs"] = groups["bacterial"] - resolved
            r[label + "_unresolved_bacterial_pct"] = (
                100 * (groups["bacterial"] - resolved) / groups["bacterial"]
            )
            r["kraken_" + label + "_direct_assigned_taxids"] = len(direct_taxids)
            r["kraken_" + label + "_resolved_ancestor_taxids"] = len(resolved_taxids)
            taxa_sets["kraken_" + label + "_direct_assigned"].update(direct_taxids)
            taxa_sets["kraken_" + label + "_resolved_ancestor"].update(resolved_taxids)
        for n in bs:
            if not n["direct"]:
                continue
            ancestors = {
                rank: (tid, name)
                for tid, rank, name in n["ancestors"]
                if rank in ["C", "G"] and named(name)
            }
            assignments.append(
                dict(
                    sample_id=s,
                    assigned_taxid=n["taxid"],
                    assigned_name=n["name"],
                    assigned_rank=n["rank"],
                    direct_assigned_pairs=n["direct"],
                    class_ancestor_taxid=ancestors.get("C", ("", ""))[0],
                    class_ancestor_name=ancestors.get("C", ("", ""))[1],
                    genus_ancestor_taxid=ancestors.get("G", ("", ""))[0],
                    genus_ancestor_name=ancestors.get("G", ("", ""))[1],
                )
            )
        summary.append(r)
        checks.append(
            dict(
                sample_id=s,
                processed_pairs=total,
                sum_all_direct_assignments=sum(n["direct"] for n in ns),
                classified_equals_group_sum=classified == sum(groups.values()),
                bacterial_direct_equals_clade=True,
                all_node_clades_reconcile=True,
            )
        )
    # Preserve both historical Bracken output sets; never mix their counts.
    phyla = defaultdict(dict)
    excluded = []
    bracken_qc = []
    differences = []
    retained_taxa = []
    for dataset, cdir, gdir in [
        ("rank_outputs", "bracken_reports_class", "bracken_reports_genus"),
        (
            "existing_figure_inputs",
            "bracken_reports_filtered_class_0.001",
            "bracken_reports_filtered_0.001",
        ),
    ]:
        for rank, d in [("C", cdir), ("G", gdir)]:
            label = "class" if rank == "C" else "genus"
            for s in samples:
                p = ROOT / d / (s + "_" + rank + ".bracken")
                rs = read(p)
                observed = set()
                bacterial_count = 0
                unknown = 0
                under = 0
                tot = 0
                all_counts = {}
                for row in rs:
                    tid = row["taxonomy_id"]
                    assert row["taxonomy_lvl"] == rank
                    assert tid not in observed
                    observed.add(tid)
                    count = int(row["new_est_reads"])
                    assert count >= 0
                    tot += count
                    all_counts[tid] = count
                    if float(row["fraction_total_reads"]) < 0.001:
                        under += 1
                    n = taxmap.get(tid)
                    if n is None:
                        unknown += 1
                        continue
                    assert int(row["kraken_assigned_reads"]) == reports_by_taxid[s].get(
                        tid, {}
                    ).get("clade", 0), (dataset, s, tid, "source assignment mismatch")
                    if not any(t == "2" for t, rr, name in n["ancestors"]):
                        continue
                    bacterial_count += count
                    if count >= 1:
                        taxa_sets[dataset + "_" + label + "_bracken_retained"].add(tid)
                        retained_taxa.append(
                            dict(
                                dataset=dataset,
                                rank=rank,
                                sample_id=s,
                                taxid=tid,
                                name=row["name"],
                                new_est_reads=count,
                                source=str(p),
                            )
                        )
                    if rank == "C":
                        anc = [
                            (t, name)
                            for t, rr, name in n["ancestors"]
                            if rr == "P" and named(name)
                        ]
                        if anc:
                            pt, pn = anc[-1]
                            phyla[dataset, s][pt] = phyla[dataset, s].get(pt, 0) + count
                        elif count:
                            excluded.append(
                                dict(
                                    dataset=dataset,
                                    sample_id=s,
                                    class_taxid=tid,
                                    class_name=row["name"],
                                    excluded_estimated_pairs=count,
                                    reason="no_named_rank_P_ancestor",
                                    source=str(p),
                                )
                            )
                assert unknown == 0, (dataset, s, rank, unknown)
                bracken_qc.append(
                    dict(
                        dataset=dataset,
                        sample_id=s,
                        rank=rank,
                        source=str(p),
                        rows=len(rs),
                        minimum_new_est_reads=min(int(x["new_est_reads"]) for x in rs),
                        rows_fraction_below_0_001=under,
                        total_estimated_pairs=tot,
                        bacterial_estimated_pairs=bacterial_count,
                        unknown_taxonomy_rows=unknown,
                    )
                )
                if dataset == "rank_outputs":
                    matching = (
                        ROOT
                        / "kraken_reports"
                        / (
                            s
                            + (
                                "_report_bracken_classes.txt"
                                if rank == "C"
                                else "_report_bracken_genuses.txt"
                            )
                        )
                    )
                    if matching.exists():
                        paths.append(matching)
                        nn = parse_report(matching)
                        mismatch = [
                            n["taxid"]
                            for n in nn
                            if n["rank"] == rank
                            and n["clade"] != all_counts.get(n["taxid"], 0)
                        ]
                        if mismatch:
                            issues.append(
                                dict(
                                    category="bracken_lineage_report_mismatch",
                                    item=s + "_" + rank,
                                    detail="rank clade counts differ for "
                                    + str(len(mismatch))
                                    + " taxids; only lineage used, never report counts",
                                )
                            )
    rankings = []
    denominators = []
    for dataset in ["rank_outputs", "existing_figure_inputs"]:
        tids = sorted({t for s in samples for t in phyla[dataset, s]})
        matrix = []
        countmatrix = []
        sum_err = 0
        for s in samples:
            den = sum(phyla[dataset, s].values())
            assert den > 0
            rr = dict(sample_id=s)
            rr.update({t: 100 * phyla[dataset, s].get(t, 0) / den for t in tids})
            sum_err = max(sum_err, abs(sum(rr[t] for t in tids) - 100))
            matrix.append(rr)
            countmatrix.append(
                dict(sample_id=s, **{t: phyla[dataset, s].get(t, 0) for t in tids})
            )
            exc = sum(
                r["excluded_estimated_pairs"]
                for r in excluded
                if r["dataset"] == dataset and r["sample_id"] == s
            )
            bacterial = next(
                r["bacterial_estimated_pairs"]
                for r in bracken_qc
                if r["dataset"] == dataset and r["sample_id"] == s and r["rank"] == "C"
            )
            assert den + exc == bacterial
            denominators.append(
                dict(
                    dataset=dataset,
                    sample_id=s,
                    phylum_resolved_class_estimated_pairs=den,
                    excluded_no_phylum_estimated_pairs=exc,
                    total_bacterial_class_estimated_pairs=bacterial,
                    excluded_pct_of_bacterial_class_estimates=100 * exc / bacterial,
                    normalized_sum_pct=sum(rr[t] for t in tids),
                )
            )
        assert sum_err < 1e-10
        write("phylum_abundance_matrix_" + dataset + "_class_derived.tsv", matrix)
        write("phylum_count_matrix_" + dataset + "_class_derived.tsv", countmatrix)
        ranked = sorted(tids, key=lambda t: (-statistics.mean(r[t] for r in matrix), t))
        for i, t in enumerate(ranked, 1):
            rankings.append(
                dict(
                    dataset=dataset,
                    rank=i,
                    phylum_taxid=t,
                    phylum_name=taxmap[t]["name"],
                    mean_abundance_pct=statistics.mean(r[t] for r in matrix),
                    median_abundance_pct=statistics.median(r[t] for r in matrix),
                    samples_nonzero=sum(r[t] > 0 for r in matrix),
                    samples_in_mean=37,
                    source_rank="C (class); aggregated to P ancestors; not native Bracken P",
                    denominator="bacterial class-level Bracken estimated counts with named phylum ancestor",
                )
            )
    # Quantify changes between C/G output sets instead of treating folder labels as filters.
    for label, rank, d1, d2 in [
        ("class", "C", "bracken_reports_class", "bracken_reports_filtered_class_0.001"),
        ("genus", "G", "bracken_reports_genus", "bracken_reports_filtered_0.001"),
    ]:
        for s in samples:
            a = {
                r["taxonomy_id"]: int(r["new_est_reads"])
                for r in read(ROOT / d1 / (s + "_" + rank + ".bracken"))
            }
            b = {
                r["taxonomy_id"]: int(r["new_est_reads"])
                for r in read(ROOT / d2 / (s + "_" + rank + ".bracken"))
            }
            shared = a.keys() & b.keys()
            changed = sum(a[t] != b[t] for t in shared)
            differences.append(
                dict(
                    sample_id=s,
                    rank=rank,
                    rank_output_taxa=len(a),
                    figure_input_taxa=len(b),
                    shared_taxa=len(shared),
                    shared_taxa_changed_estimates=changed,
                    figure_is_simple_row_filter=(changed == 0 and b.keys() <= a.keys()),
                )
            )
    write("sample_sets.tsv", sets)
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
        rule = (
            "direct assignments >0 at exact named rank"
            if name.endswith("direct_assigned")
            else (
                "positive original assignments at rank or descendants with named rank ancestor"
                if name.endswith("resolved_ancestor")
                else "existing rows with new_est_reads >=1; bacterial subtree taxid 2; no added relative-abundance filter"
            )
        )
        taxa_counts.append(dict(taxon_set=name, distinct_taxids=len(ids), rule=rule))
    write("retained_taxon_counts.tsv", taxa_counts)
    write(
        "retained_taxon_ids.tsv",
        [
            dict(taxon_set=name, taxid=t, name=taxmap[t]["name"])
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
        _hg_Path(_cli.samples),
    ]:
        paths.append(p)
    manifest = []
    for p in sorted(set(paths)):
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
                (r["phylum_name"], r["mean_abundance_pct"])
                for r in rankings
                if r["dataset"] == dataset and r["rank"] <= 5
            ],
        )
    print(taxa_counts)


if __name__ == "__main__":
    main()
