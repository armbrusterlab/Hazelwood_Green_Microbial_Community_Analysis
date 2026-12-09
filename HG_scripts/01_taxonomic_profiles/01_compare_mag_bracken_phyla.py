"""Compare bacterial composition from recovered genomes and classified reads.

Puts the recovered genomes (MAGs) and Bracken read estimates on a shared set
of phylum names so their abundance profiles can be compared. Checks changes
from the earlier taxonomy mapping and reports genomes whose phylum cannot
be matched to the Kraken database.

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

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Compare bacterial composition from recovered genomes and classified reads.')
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--previous-comparison-dir", required=True, help='Previous comparison dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--catalog-output-dir", required=True, help='Directory for generated catalog comparison tables.', metavar="PATH")
    parser.add_argument("--official-taxonomy-dir", required=True, help='Official taxonomy dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--bracken-dir", required=True, help='Bracken dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--kraken-taxonomy", required=True, help='Kraken taxonomy path.', metavar="PATH")
    parser.add_argument("--plot-script", default=str(_hg_Path(__file__).with_name("plot_comparison.py")), help="Path to the existing comparison plotting module.", metavar="PATH")
    parser.add_argument("--catalog-run-dir", required=True, help="Global catalog run used by the plotting module.", metavar="PATH")
    parser.add_argument("--figure-input-dir", required=True, help="Saved sample order and phylum color mapping tables.", metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: external resources and original input/output locations.
CONFIG_KRAKEN_TAXONOMY = _cli.kraken_taxonomy





from pathlib import Path
from collections import Counter, defaultdict
import csv
import json
import hashlib
import math
import statistics
import xml.etree.ElementTree as ET
import importlib.util

ROOT = _hg_Path(_cli.project_dir)
OUT = _hg_Path(_cli.output_dir)
OUT.mkdir(parents=True, exist_ok=True)
OLD = _hg_Path(_cli.previous_comparison_dir)
G = _hg_Path(_cli.catalog_output_dir)
BASEOFFICIAL = _hg_Path(_cli.official_taxonomy_dir)
N = _hg_Path(_cli.bracken_dir)
SOURCES = {}


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def source(p):
    p = Path(p)
    if p not in SOURCES:
        SOURCES[p] = (sha(p), p.stat().st_size, p.stat().st_mtime_ns)
    return p


def read(p):
    with source(p).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rows):
    rows = list(rows)
    with (OUT / name).open("w") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def matrix(name, data, samples, keys):
    write(
        name,
        [dict(sample_id=s, **{k: data[s].get(k, 0) for k in keys}) for s in samples],
    )


def phylum(lineage):
    return next((v[3:] for v in lineage.split(";") if v.startswith("p__")), "")


def normalize(data, samples, keys):
    result = {}
    for s in samples:
        den = sum(data[s].values())
        assert den > 0, s
        result[s] = {k: 100 * data[s].get(k, 0) / den for k in keys}
        assert math.isclose(sum(result[s].values()), 100, abs_tol=1e-9)
    return result


def main():
    old = {
        r["species_cluster_id"]: r
        for r in read(OLD / "representative_taxonomy_crosswalk.tsv")
    }
    tax = {
        r["species_cluster_id"]: r
        for r in read(G / "03_catalog/species_cluster_gtdb_taxonomy.tsv")
    }
    bacterial = {
        cid for cid, r in tax.items() if r["classification"].startswith("d__Bacteria")
    }
    assert 357 <= len(bacterial) <= 359
    snapshot = {}
    nameids = defaultdict(list)
    for line in source(Path(CONFIG_KRAKEN_TAXONOMY)).open():
        x = [x.strip() for x in line.split("|")]
        snapshot[x[0]] = dict(parent=x[1], rank=x[2], name=x[4])
        if x[2] == "P":
            nameids[x[4]].append(x[0])
    # Stable taxid/synonym evidence for the ten earlier unmatched-name MAGs.
    # Names below are explicitly supported by NCBI Taxonomy records, not inferred spelling matches.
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
        r.findtext("TaxId"): r
        for r in ET.parse(source(OUT / "taxonomy_evidence/seven_phylum_records.xml"))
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
        # Include the quoted historical Candidatus names displayed in NCBI synonym authorities.
        for x in list(aliases):
            if x.startswith('"') and '"' in x[1:]:
                aliases.append(x.split('"')[1])
        aliases = sorted(set(aliases + [rec.findtext("ScientificName")]))
        same_id = tid in snapshot and snapshot[tid]["rank"] == "P"
        alias_hits = [(alias, t) for alias in aliases for t in nameids.get(alias, [])]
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
            r["Genome ID"]: r
            for r in read(OUT / "runs" / name / "ncbi_majority_vote.tsv")
        }
    assignments = []
    project = {}
    conflicts = set()
    for cid in sorted(bacterial):
        r = tax[cid]
        name = (
            "direct_two"
            if cid in {"SPC0037", "SPC0071"}
            else (
                "independent"
                if "site_independent" in r["gtdb_summary_file"]
                else (
                    "coassembly_GP1"
                    if "final_catalog_GP1" in r["gtdb_summary_file"]
                    else "coassembly"
                )
            )
        )
        assert r["user_genome"] in official[name], (cid, "missing official conversion")
        x = official[name][r["user_genome"]]
        assert x["GTDB classification"] == r["classification"]
        label = phylum(x["Majority vote NCBI classification"])
        prev = old[cid]
        ids = nameids.get(label, [])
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
            project[cid] = ids[0]
        previous_name = prev["ncbi_phylum_name"] or prev["candidate_phylum"]
        relation = (
            "agreement"
            if label and label == previous_name
            else (
                "conflict"
                if label
                and previous_name
                and prev["crosswalk_status"] == "supported_projection"
                else (
                    "different_from_previous_candidate"
                    if label and previous_name
                    else "newly_named" if label else "official_phylum_unresolved"
                )
            )
        )
        if relation == "conflict":
            conflicts.add(cid)
        scope = (
            "new_direct_classification"
            if cid in {"SPC0037", "SPC0071"}
            else (
                "previously_supported_285"
                if prev["crosswalk_status"] == "supported_projection"
                else (
                    "previously_unresolved_62"
                    if prev["crosswalk_status"] == "unresolved_lineage_correspondence"
                    else "previously_snapshot_absent_10"
                )
            )
        )
        assignments.append(
            dict(
                species_cluster_id=cid,
                representative_mag_id=r["representative_mag_id"],
                source_GTDBTk_run=name,
                user_genome=r["user_genome"],
                GTDB_classification=r["classification"],
                previous_status=prev["crosswalk_status"],
                previous_phylum_name=prev["ncbi_phylum_name"],
                previous_candidate_phylum=prev["candidate_phylum"],
                previous_snapshot_phylum_taxid=prev["ncbi_phylum_taxid"],
                priority_group=scope,
                official_NCBI_classification=x["Majority vote NCBI classification"],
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
        [r for r in assignments if r["priority_group"] == "previously_unresolved_62"],
    )
    write(
        "previous_ten_snapshot_absent_review.tsv",
        [
            dict(
                **r,
                **{
                    "taxid_audit_" + k: v
                    for k, v in by_name[
                        old[r["species_cluster_id"]]["candidate_phylum"]
                    ].items()
                },
            )
            for r in assignments
            if r["priority_group"] == "previously_snapshot_absent_10"
        ],
    )
    write(
        "conflicting_phylum_assignments.tsv",
        [r for r in assignments if r["species_cluster_id"] in conflicts],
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
            else [r for r in assignments if r["priority_group"] == scope]
        )
        summary_groups.append(
            dict(
                group=scope,
                MAGs=len(rows),
                official_named_phylum=sum(
                    bool(r["official_NCBI_phylum"]) for r in rows
                ),
                official_phylum_unresolved=sum(
                    not r["official_NCBI_phylum"] for r in rows
                ),
                revised_snapshot_compatible=sum(
                    bool(r["revised_snapshot_phylum_taxid"]) for r in rows
                ),
                official_named_but_snapshot_absent=sum(
                    bool(r["official_NCBI_phylum"])
                    and not r["revised_snapshot_phylum_taxid"]
                    for r in rows
                ),
                agreements_with_previous_named_or_candidate=sum(
                    r["comparison_with_previous"] == "agreement" for r in rows
                ),
                conflicts_with_previous_supported=sum(
                    r["comparison_with_previous"] == "conflict" for r in rows
                ),
            )
        )
    write("assignment_comparison_summary.tsv", summary_groups)
    meta = read(OLD / "sample_order.tsv")
    samples = [r["sample_id"] for r in meta]
    assert len(samples) == 37
    weightrows = read(
        G / "05_matrices/sample_by_cluster_trimmed_mean_presence_filtered.tsv"
    )
    weights = {
        r["sample_id"]: {cid: float(r[cid]) for cid in bacterial} for r in weightrows
    }
    assert set(weights) == set(samples)
    mask = {
        r["sample_id"]: r
        for r in read(G / "05_matrices/sample_by_cluster_presence.tsv")
    }
    for s in samples:
        for cid in bacterial:
            assert weights[s][cid] == 0 or int(mask[s][cid]) == 1
    brcounts = {
        r["sample_id"]: {t: int(v) for t, v in r.items() if t != "sample_id"}
        for r in read(N / "phylum_estimated_count_matrix.tsv")
    }
    assert set(brcounts) == set(samples)
    keys = sorted(
        set(project.values()) | set(next(iter(brcounts.values()))),
        key=lambda t: snapshot[t]["name"],
    )
    labels = [snapshot[t]["name"] for t in keys]
    names = {t: snapshot[t]["name"] for t in keys}
    projected = {
        s: {
            t: sum(weights[s][c] for c in bacterial if project.get(c) == t)
            for t in keys
        }
        for s in samples
    }
    mag = normalize(projected, samples, keys)
    br = normalize(brcounts, samples, keys)
    heldout = {
        s: {
            t: sum(
                weights[s][c]
                for c in bacterial
                if c not in conflicts and project.get(c) == t
            )
            for t in keys
        }
        for s in samples
    }
    strict = normalize(heldout, samples, keys)
    old_denoms = {
        r["sample_id"]: r
        for r in read(BASEOFFICIAL / "per_sample_unresolved_coverage.tsv")
    }
    old_bc = {
        r["sample_id"]: r
        for r in read(BASEOFFICIAL / "per_sample_Bray_Curtis_revised_and_bounds.tsv")
    }
    bycid = {r["species_cluster_id"]: r for r in assignments}
    coverage = []
    contributors = []
    bc = []
    full = {}
    named_all = {}
    full_ncbi_keys = sorted(
        {r["official_NCBI_phylum"] for r in assignments if r["official_NCBI_phylum"]}
    ) + ["Unresolved_NCBI_phylum"]
    for s in samples:
        total = sum(weights[s].values())
        known = sum(projected[s].values())
        unresolved = sum(
            weights[s][c] for c in bacterial if not bycid[c]["official_NCBI_phylum"]
        )
        absent = sum(
            weights[s][c]
            for c in bacterial
            if bycid[c]["official_NCBI_phylum"] and c not in project
        )
        excluded = total - known
        assert math.isclose(unresolved + absent, excluded, abs_tol=1e-7)
        coverage.append(
            dict(
                sample_id=s,
                all_detected_bacterial_trimmed_mean_coverage=total,
                snapshot_compatible_coverage=known,
                official_unresolved_phylum_coverage=unresolved,
                official_named_but_snapshot_absent_coverage=absent,
                total_excluded_coverage=excluded,
                official_unresolved_phylum_pct=100 * unresolved / total,
                official_named_but_snapshot_absent_pct=100 * absent / total,
                total_excluded_pct=100 * excluded / total,
                retained_for_comparison_pct=100 * known / total,
                previous_excluded_pct=float(old_denoms[s]["total_excluded_pct"]),
                excluded_pct_change=100 * excluded / total
                - float(old_denoms[s]["total_excluded_pct"]),
                conflicting_assignment_coverage_pct=100
                * sum(weights[s][c] for c in conflicts)
                / total,
            )
        )
        allc = []
        for cid in bacterial:
            if weights[s][cid] <= 0 or cid in project:
                continue
            r = bycid[cid]
            allc.append(
                dict(
                    sample_id=s,
                    species_cluster_id=cid,
                    trimmed_mean_coverage=weights[s][cid],
                    pct_of_all_bacterial_coverage=100 * weights[s][cid] / total,
                    pct_of_excluded_coverage=(
                        100 * weights[s][cid] / excluded if excluded else 0
                    ),
                    GTDB_phylum=old[cid]["gtdb_phylum"],
                    official_NCBI_phylum=r["official_NCBI_phylum"],
                    exclusion_reason=r["revised_status"],
                    previous_status=r["previous_status"],
                )
            )
        allc.sort(key=lambda r: -r["trimmed_mean_coverage"])
        for i, r in enumerate(allc, 1):
            contributors.append(dict(rank_within_sample=i, **r))
        distance = sum(abs(mag[s][t] - br[s][t]) for t in keys) / 200
        knownp = {t: projected[s][t] / total for t in keys}
        lower = sum(max(knownp[t] - br[s][t] / 100, 0) for t in keys)
        upper = 1 - sum(min(knownp[t], br[s][t] / 100) for t in keys)
        assert -1e-12 <= lower <= upper + 1e-12 <= 1 + 1e-12
        bc.append(
            dict(
                sample_id=s,
                revised_conditional_Bray_Curtis=distance,
                previous_conditional_Bray_Curtis=float(
                    old_bc[s]["revised_conditional_Bray_Curtis"]
                ),
                change=distance - float(old_bc[s]["revised_conditional_Bray_Curtis"]),
                full_bacterial_Bray_Curtis_lower_bound=lower,
                full_bacterial_Bray_Curtis_upper_bound=upper,
                conflicts_held_unresolved_conditional_Bray_Curtis=sum(
                    abs(strict[s][t] - br[s][t]) for t in keys
                )
                / 200,
            )
        )
        full[s] = {names[t]: 100 * knownp[t] for t in keys}
        full[s]["Unresolved_NCBI_phylum"] = 100 * unresolved / total
        full[s]["Named_phylum_absent_from_Kraken_database"] = 100 * absent / total
        named_all[s] = {
            p: 100
            * sum(
                weights[s][c]
                for c in bacterial
                if (bycid[c]["official_NCBI_phylum"] or "Unresolved_NCBI_phylum") == p
            )
            / total
            for p in full_ncbi_keys
        }
        assert math.isclose(sum(full[s].values()), 100, abs_tol=1e-9) and math.isclose(
            sum(named_all[s].values()), 100, abs_tol=1e-9
        )
    write("per_sample_unresolved_coverage.tsv", coverage)
    write("excluded_MAG_coverage_contributors_all_samples.tsv", contributors)
    write(
        "GP6_30A_meta_S161_excluded_MAGs.tsv",
        [r for r in contributors if r["sample_id"] == "GP6_30A_meta_S161"],
    )
    write("per_sample_Bray_Curtis_revised_and_bounds.tsv", bc)
    for stem, data in [
        ("MAG_revised_aligned_percent", mag),
        ("Bracken_aligned_percent", br),
        ("MAG_conflicts_held_unresolved_percent", strict),
    ]:
        matrix(stem + "_taxid.tsv", data, samples, keys)
        matrix(
            stem + ".tsv",
            {s: {names[t]: data[s][t] for t in keys} for s in samples},
            samples,
            labels,
        )
    matrix(
        "MAG_full_bacterial_percent_with_unresolved.tsv",
        full,
        samples,
        labels + ["Unresolved_NCBI_phylum", "Named_phylum_absent_from_Kraken_database"],
    )
    matrix(
        "MAG_all_official_NCBI_phyla_percent.tsv", named_all, samples, full_ncbi_keys
    )
    stats = []
    for t in keys:
        a = [mag[s][t] for s in samples]
        b = [br[s][t] for s in samples]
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
        key=lambda r: -(r["MAG_mean_abundance_pct"] + r["Bracken_mean_abundance_pct"])
    )
    write("phylum_comparison_revised.tsv", stats)
    # Reuse the established paired-bar layout and frozen native phylum palette;
    # direct every output into this separate revision folder.
    spec = importlib.util.spec_from_file_location(
        "previous_plot", Path(_cli.plot_script)
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    _cli.plot_png = str(OUT / "paired_MAG_Bracken_bacterial_phyla_top20.png")
    module.configure(_cli)
    module.OUT = OUT
    module.plot_comparison(mag, br, keys, names, stats, meta)
    # Explicitly trace contributor amounts across all samples, including zeros.
    global_contrib = []
    for cid in sorted(bacterial - project.keys()):
        global_contrib.append(
            dict(
                species_cluster_id=cid,
                official_NCBI_phylum=bycid[cid]["official_NCBI_phylum"],
                reason=bycid[cid]["revised_status"],
                mean_pct_of_bacterial_MAG_coverage=statistics.mean(
                    100 * weights[s][cid] / sum(weights[s].values()) for s in samples
                ),
                samples_detected=sum(weights[s][cid] > 0 for s in samples),
            )
        )
    global_contrib.sort(key=lambda r: -r["mean_pct_of_bacterial_MAG_coverage"])
    write("excluded_MAGs_ranked_across_37_samples.tsv", global_contrib)
    summary = dict(
        samples=37,
        bacterial_representatives=len(bacterial),
        comparison_groups=summary_groups,
        conflicts=sorted(conflicts),
        revised_snapshot_compatible_MAGs=len(project),
        official_named_phylum_MAGs=sum(
            bool(r["official_NCBI_phylum"]) for r in assignments
        ),
        Bray_Curtis_mean=statistics.mean(
            r["revised_conditional_Bray_Curtis"] for r in bc
        ),
        Bray_Curtis_median=statistics.median(
            r["revised_conditional_Bray_Curtis"] for r in bc
        ),
        Bray_Curtis_min=min(r["revised_conditional_Bray_Curtis"] for r in bc),
        Bray_Curtis_max=max(r["revised_conditional_Bray_Curtis"] for r in bc),
        mean_full_bacterial_Bray_Curtis_lower_bound=statistics.mean(
            r["full_bacterial_Bray_Curtis_lower_bound"] for r in bc
        ),
        mean_full_bacterial_Bray_Curtis_upper_bound=statistics.mean(
            r["full_bacterial_Bray_Curtis_upper_bound"] for r in bc
        ),
        mean_excluded_bacterial_coverage_pct=statistics.mean(
            r["total_excluded_pct"] for r in coverage
        ),
        GP6_30A=next(r for r in coverage if r["sample_id"] == "GP6_30A_meta_S161"),
        conflicts_held_unresolved_mean_Bray_Curtis=statistics.mean(
            r["conflicts_held_unresolved_conditional_Bray_Curtis"] for r in bc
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
