"""Estimate how common each bacterial phylum is in each sample.

Runs Bracken on the saved Kraken reports to estimate abundance directly at the
phylum level. Checks the database against the original results, then makes
abundance tables, ranks the most common phyla, and draws a composition plot.
Percentages are calculated within the bacteria assigned to a phylum.

Usage:
    python3 01_bracken_phylum.py \
        --input-dir /path/to/input_dir \
        --output-dir /path/to/output_dir \
        --bracken-script /path/to/bracken_script \
        --database-dir /path/to/database_dir \
        --bracken-metadata-dir /path/to/bracken_metadata_dir \
        --samples /path/to/samples.tsv

Requirements:
    Python 3, Matplotlib, Bracken, and configured input and tool paths.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Estimate how common each bacterial phylum is in each sample.')
    parser.add_argument("--input-dir", required=True, help='Directory containing the original input files and their recorded relative names.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--bracken-python", default=_hg_sys.executable, help='Bracken python path.', metavar="PATH")
    parser.add_argument("--bracken-script", required=True, help='Bracken script path.', metavar="PATH")
    parser.add_argument("--database-dir", required=True, help='Directory containing the matching Bracken database files.', metavar="PATH")
    parser.add_argument("--bracken-metadata-dir", required=True, help='Conda metadata directory containing bracken-*.json for the version record.', metavar="PATH")
    parser.add_argument("--samples", required=True, help='Samples path.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: external resources and original input/output locations.




CONFIG_PATH_05 = _cli.bracken_metadata_dir

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import csv
import json
import hashlib
import statistics
import subprocess
import shutil
import math
import os

ROOT = _hg_Path(_cli.input_dir)
OUT = _hg_Path(_cli.output_dir)
OUT.mkdir(parents=True, exist_ok=True)
PYTHON = _hg_Path(_cli.bracken_python)
EST = _hg_Path(_cli.bracken_script)
DB = _hg_Path(_cli.database_dir)
DISTR = DB / "database150mers.kmer_distrib"
RELEASE = "Standard 2025-04-02"
BASEURL = "https://genome-idx.s3.amazonaws.com/kraken/standard_20250402/"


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


def report_nodes(p):
    result = []
    stack = []
    with open(p) as h:
        for a in csv.reader(h, delimiter="\t"):
            raw = a[5]
            depth = len(raw) - len(raw.lstrip())
            while stack and stack[-1]["depth"] >= depth:
                stack.pop()
            r = dict(
                taxid=a[4],
                rank=a[3],
                name=raw.strip(),
                clade=int(a[1]),
                direct=int(a[2]),
                depth=depth,
                parent=stack[-1]["taxid"] if stack else None,
                ancestors=[x["taxid"] for x in stack] + [a[4]],
            )
            result.append(r)
            stack.append(r)
    return result


def estimate(s, level):
    folder = OUT / (
        "compatibility/original_release" if level == "C" else "phylum_outputs"
    )
    folder.mkdir(exist_ok=True, parents=True)
    source = OUT / "input_reports" / (s + "_report.txt")
    dest = folder / (s + "_" + level + ".bracken")
    report = folder / (s + "_" + level + ".report.txt")
    log = folder / (s + "_" + level + ".log")
    args = [
        str(PYTHON),
        str(EST),
        "-i",
        str(source),
        "-k",
        str(DISTR),
        "-l",
        level,
        "-t",
        "10",
        "-o",
        str(dest),
        "--out-report",
        str(report),
    ]
    with log.open("w") as h:
        subprocess.run(args, check=True, stdout=h, stderr=subprocess.STDOUT)
    (folder / (s + "_" + level + ".command.json")).write_text(
        json.dumps(args, indent=2) + "\n"
    )
    if level == "C":
        expected = read(ROOT / "bracken_reports_class" / (s + "_C.bracken"))
        observed = read(dest)
        # Compare all fields independently of output ordering.
        assert {r["taxonomy_id"]: r for r in observed} == {
            r["taxonomy_id"]: r for r in expected
        }, ("Original distribution compatibility failed", s)
        return dict(
            sample_id=s,
            rank="C",
            archived_estimate_rows=len(expected),
            all_estimate_fields_exact_match=True,
            source=str(ROOT / "bracken_reports_class" / (s + "_C.bracken")),
            reproduced_output=str(dest),
            explicit_report_path=str(report),
        )
    return dest


def main():
    for d in ["input_reports", "figures", "compatibility", "phylum_outputs"]:
        (OUT / d).mkdir(exist_ok=True)
    expected_md5 = {
        line.split()[1]: line.split()[0]
        for line in (DB / "standard.md5").read_text().splitlines()
        if len(line.split()) == 2
    }
    for p in [DISTR, DB / "ktaxonomy.tsv"]:
        assert hashlib.md5(p.read_bytes()).hexdigest() == expected_md5[p.name], p
    assert expected_md5[DISTR.name] == "b29c5fc72ea61b0685a00b013b8ed0b6"
    taxonomy = {}
    for line in (DB / "ktaxonomy.tsv").read_text().splitlines():
        a = [x.strip() for x in line.split("|")]
        taxonomy[a[0]] = dict(taxid=a[0], parent=a[1], rank=a[2], name=a[4])

    def ancestors(t):
        seen = set()
        result = []
        while t not in seen:
            seen.add(t)
            result.append(t)
            t = taxonomy[t]["parent"]
        return result

    members = [
        r["sample_id"]
        for r in read(
            _hg_Path(_cli.samples)
        )
    ]
    assert len(members) == len(set(members)) == 37
    # Preserve the existing figure sample order.
    prior = (
        ROOT
        / "bracken_reports_filtered_phylum_0.001/bracken_phylum_bacteria_only_relative_abundance.tsv"
    )
    with prior.open() as h:
        samples = next(csv.reader(h, delimiter="\t"))[1:]
    assert set(samples) == set(members) and len(samples) == 37
    original = {}
    taxonomy_checks = []
    input_rows = []
    rawnodes = {}
    # Snapshot every file in the source report directory, including derived files.
    protected = {
        p: dict(sha256=sha(p), bytes=p.stat().st_size, mtime_ns=p.stat().st_mtime_ns)
        for p in (ROOT / "kraken_reports").iterdir()
        if p.is_file() and not p.name.endswith("_kraken_output.txt")
    }
    for s in samples:
        src = ROOT / "kraken_reports" / (s + "_report.txt")
        dst = OUT / "input_reports" / src.name
        before = sha(src)
        shutil.copyfile(src, dst)
        assert sha(dst) == before
        original[s] = before
        ns = report_nodes(src)
        rawnodes[s] = ns
        intermediate_rank_differences = 0
        for n in ns:
            if n["taxid"] == "0":
                continue
            assert n["taxid"] in taxonomy, (s, n["taxid"], "missing original taxonomy")
            t = taxonomy[n["taxid"]]
            assert t["name"] == n["name"], (s, n["taxid"], "taxonomy name mismatch")
            if n["rank"] in ["P", "C", "O", "F", "G", "S"] or t["rank"] in [
                "P",
                "C",
                "O",
                "F",
                "G",
                "S",
            ]:
                assert t["rank"] == n["rank"], (
                    s,
                    n["taxid"],
                    "canonical taxonomy rank mismatch",
                )
            elif t["rank"] != n["rank"]:
                intermediate_rank_differences += 1
            if n["parent"] is not None:
                assert t["parent"] == n["parent"], (s, n["taxid"], "parent mismatch")
        taxonomy_checks.append(
            dict(
                sample_id=s,
                taxonomic_nodes_checked=len(ns) - 1,
                all_ids_names_canonical_ranks_and_parents_match_original_release=True,
                intermediate_K_vs_R_rank_encoding_differences=intermediate_rank_differences,
            )
        )
        input_rows.append(
            dict(
                sample_id=s,
                original_Kraken_report=str(src),
                snapshot_report=str(dst),
                sha256=before,
            )
        )
    write("input_reports.tsv", input_rows)
    write("taxonomy_compatibility.tsv", taxonomy_checks)
    print("Original taxonomy matches all 37 report hierarchies.", flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        compat = list(pool.map(lambda s: estimate(s, "C"), samples))
    write("class_reproduction_validation.tsv", compat)
    print(
        "All 37 archived class estimates reproduced exactly with the original distribution.",
        flush=True,
    )
    with ThreadPoolExecutor(max_workers=4) as pool:
        outputs = list(pool.map(lambda s: estimate(s, "P"), samples))
    counts = {}
    excluded = []
    denoms = []
    taxonmeta = {}
    long = []
    for s, p in zip(samples, outputs):
        rows = read(p)
        assert rows and all(r["taxonomy_lvl"] == "P" for r in rows)
        assert len(rows) == len({r["taxonomy_id"] for r in rows})
        bc = {}
        excluded_count = 0
        for r in rows:
            tid = r["taxonomy_id"]
            number = int(r["new_est_reads"])
            assert number >= 0 and tid in taxonomy
            assert taxonomy[tid]["rank"] == "P"
            lineage = ancestors(tid)
            if "2" in lineage:
                assert not any(
                    x in r["name"].lower() for x in ["unclassified", "unresolved"]
                ), r
                bc[tid] = number
                taxonmeta[tid] = r["name"]
            else:
                excluded_count += number
                excluded.append(
                    dict(
                        sample_id=s,
                        taxid=tid,
                        name=r["name"],
                        estimated_pair_units=number,
                        reason="nonbacterial_phylum",
                        source=str(p),
                    )
                )
        den = sum(bc.values())
        assert den > 0
        counts[s] = bc
        ns = rawnodes[s]
        bacteria = next(n["clade"] for n in ns if n["taxid"] == "2")
        resolved = sum(
            n["clade"] for n in ns if n["rank"] == "P" and "2" in n["ancestors"]
        )
        # This is an original-assignment quantity, not subtraction of Bracken profiles.
        unresolved = bacteria - resolved
        assert unresolved >= 0
        denoms.append(
            dict(
                sample_id=s,
                bacterial_phylum_Bracken_estimated_pair_units=den,
                excluded_nonbacterial_phylum_estimated_pair_units=excluded_count,
                total_native_P_estimated_pair_units=sum(
                    int(r["new_est_reads"]) for r in rows
                ),
                bacterial_phyla_retained=len(bc),
                original_Kraken_bacterial_pairs=bacteria,
                original_bacterial_pairs_without_rank_P_ancestor=unresolved,
                source_native_P=str(p),
            )
        )
        assert den + excluded_count == denoms[-1]["total_native_P_estimated_pair_units"]
    tids = sorted(
        taxonmeta,
        key=lambda t: (
            -statistics.mean(
                counts[s].get(t, 0) / sum(counts[s].values()) for s in samples
            ),
            t,
        ),
    )
    abundance = []
    matrix = []
    ranking = []
    for s in samples:
        den = sum(counts[s].values())
        r = dict(sample_id=s)
        r.update({t: 100 * counts[s].get(t, 0) / den for t in tids})
        abundance.append(r)
        matrix.append(dict(sample_id=s, **{t: counts[s].get(t, 0) for t in tids}))
        assert math.isclose(sum(r[t] for t in tids), 100, abs_tol=1e-10)
        for t in tids:
            long.append(
                dict(
                    sample_id=s,
                    phylum_taxid=t,
                    phylum_name=taxonmeta[t],
                    estimated_pair_units=counts[s].get(t, 0),
                    bacterial_phylum_denominator=den,
                    relative_abundance_pct=r[t],
                )
            )
    for i, t in enumerate(tids, 1):
        vals = [r[t] for r in abundance]
        ranking.append(
            dict(
                rank=i,
                phylum_taxid=t,
                phylum_name=taxonmeta[t],
                mean_relative_abundance_pct=statistics.mean(vals),
                median_relative_abundance_pct=statistics.median(vals),
                minimum_relative_abundance_pct=min(vals),
                maximum_relative_abundance_pct=max(vals),
                samples_nonzero=sum(x > 0 for x in vals),
                samples_in_mean=37,
                sum_sample_percentages=sum(vals),
                mean_denominator=37,
            )
        )
    write("phylum_estimated_count_matrix.tsv", matrix)
    write("phylum_relative_abundance_matrix_pct.tsv", abundance)
    write("phylum_abundance_long.tsv", long)
    write("phylum_rankings.tsv", ranking)
    write("top_five_bacterial_phyla.tsv", ranking[:5])
    write("sample_denominators.tsv", denoms)
    write(
        "excluded_nonbacterial_phyla.tsv",
        excluded,
        fields=[
            "sample_id",
            "taxid",
            "name",
            "estimated_pair_units",
            "reason",
            "source",
        ],
    )
    write(
        "phylum_taxonomy.tsv",
        [
            dict(
                phylum_taxid=t,
                phylum_name=taxonmeta[t],
                rank="P",
                bacterial_ancestor_taxid="2",
                lineage_taxids=";".join(reversed(ancestors(t))),
            )
            for t in tids
        ],
    )
    plot(samples, tids, taxonmeta, abundance)
    untouched = []
    for p, snapshot in protected.items():
        st = p.stat()
        ok = (
            sha(p) == snapshot["sha256"]
            and st.st_size == snapshot["bytes"]
            and st.st_mtime_ns == snapshot["mtime_ns"]
        )
        assert ok, (p, "source changed")
        untouched.append(dict(path=str(p), **snapshot, unchanged_after_run=True))
    write("source_integrity.tsv", untouched)
    versions = json.loads(next(Path(CONFIG_PATH_05).glob("bracken-*.json")).read_text())
    manifest = dict(
        database_release=RELEASE,
        publisher="Langmead Lab Kraken2/Bracken indexes",
        release_page="https://benlangmead.github.io/aws-indexes/k2",
        distribution_url=BASEURL + DISTR.name,
        taxonomy_url=BASEURL + "ktaxonomy.tsv",
        checksum_manifest_url=BASEURL + "standard.md5",
        read_length=150,
        Bracken_rank="P",
        count_threshold=10,
        Bracken_version=versions["version"],
        est_abundance_script_sha256=sha(EST),
        distribution_md5=expected_md5[DISTR.name],
        distribution_sha256=sha(DISTR),
        taxonomy_md5=expected_md5["ktaxonomy.tsv"],
        taxonomy_sha256=sha(DB / "ktaxonomy.tsv"),
        class_compatibility="all fields exact for all 37 samples",
        taxonomy_compatibility="all original report IDs, names, canonical P/C/O/F/G/S ranks and parent edges exact; ktaxonomy encodes intermediate K ranks as R offsets",
        counting_unit="estimated original paired-fragment units; not individual mate counts",
    )
    (OUT / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    lines = [
        "# Native phylum-level Bracken: 37 samples",
        "",
        "Bracken 3.1 was run at **P**, with **150-bp distribution** and **count threshold 10**, on snapshots of all 37 original Kraken2 reports. The recovered distribution is from **Standard 2025-04-02**, the archive recorded in the historical project database listing. It matches the publisher MD5 and reproduces every archived class estimate field in all 37 samples. All original report taxonomy IDs, names, canonical P/C/O/F/G/S ranks and parent edges match the recovered taxonomy. The publisher ktaxonomy file encodes intermediate kingdom K ranks as R offsets; this does not change parentage or phylum selection and is recorded in the compatibility table.",
        "",
        "| Mean rank | Bacterial phylum | Taxonomic ID | Mean abundance (%) | Nonzero samples / 37 |",
        "|---|---|---:|---:|---:|",
    ]
    for r in ranking[:5]:
        lines.append(
            f"| {r['rank']} | {r['phylum_name']} | {r['phylum_taxid']} | {r['mean_relative_abundance_pct']:.6f} | {r['samples_nonzero']} / 37 |"
        )
    lines += [
        "",
        "**Denominator:** within each sample, sum `new_est_reads` over all retained native rank-P rows descending from Bacteria (taxid 2). Relative abundance is each phylum estimate divided by that sum, multiplied by 100. Nonbacterial phyla are excluded by taxonomy, with counts retained in `excluded_nonbacterial_phyla.tsv`. Unclassified and above-phylum assignments are outside this phylum-resolved denominator. No extra relative-abundance filter or rare-phyla collapsing was applied.",
        "",
        "Ranks use the arithmetic mean of all **37** sample percentages, explicitly filling absent phyla with zeros. They are not pooled read proportions and are not the mean over detected samples only. All profiles sum to 100%. Original bacterial assignments without a phylum ancestor are reported separately in `sample_denominators.tsv`; that original Kraken quantity is not an estimate of Bracken bacterial exclusions.",
        "",
        "The figure uses exactly the saved native-P count-derived matrix and the same full-taxon ordering as the rankings. All bacterial phyla are plotted; the existing 37-sample order, stacked-bar layout, figure size, palette family and typography are retained. The axis explicitly states the denominator. New PNG, PDF and SVG files are in `figures/`; the old class-derived figure is preserved.",
        "",
        "## Provenance and source preservation",
        "",
        f"Recovered files: [publisher checksum manifest]({BASEURL}standard.md5), [150-bp distribution]({BASEURL}{DISTR.name}), [matching taxonomy]({BASEURL}ktaxonomy.tsv). Release information: [publisher index](https://benlangmead.github.io/aws-indexes/k2). The 2024 PlusPFP and June-2026 capped-standard candidates were rejected because they did not reproduce existing class estimates.",
        "",
        "During the first compatibility test, Bracken’s default report path replaced one derived class report. It was restored by reproducing it with the correct original distribution, and its complete SHA-256 and recorded nanosecond modification time match the pre-test audit. The restoration is documented in `source_report_restoration.json`. Original Kraken assignment reports and Bracken abundance tables were never altered. Every report source is checked unchanged after the production run; production commands use input snapshots and explicit `--out-report` paths.",
        "",
        "## Files and reproduction",
        "",
        "- `top_five_bacterial_phyla.tsv`, `phylum_rankings.tsv`: native-P means, ranks and zeros-inclusive sample counts.",
        "- `phylum_relative_abundance_matrix_pct.tsv`, `phylum_estimated_count_matrix.tsv`, `phylum_abundance_long.tsv`: exact common data source for ranking and figure.",
        "- `sample_denominators.tsv`, `phylum_taxonomy.tsv`, `excluded_nonbacterial_phyla.tsv`: denominator and taxonomic selection audits.",
        "- `phylum_outputs/`: all 37 native P estimates, corresponding Bracken reports, command JSON and logs.",
        "- `class_reproduction_validation.tsv`, `taxonomy_compatibility.tsv`, `source_integrity.tsv`, `run_manifest.json`, `validation.json`: matching-database evidence and source preservation.",
        "- `input_reports/`, `database/`, `input_reports.tsv`: source snapshots and checksum-verified dependencies.",
        "",
        "Reproduce with `/usr/bin/python3 run_native_phylum.py`. The matching database discovery supersedes the earlier opening-paragraph audit’s “database identity/date unavailable” flag; native-P results here supersede its explicitly labelled class-derived phylum alternatives. Other opening-paragraph metrics were not recalculated or overwritten.",
    ]
    (OUT / "report.md").write_text("\n".join(lines) + "\n")
    (OUT / "validation.json").write_text(
        json.dumps(
            dict(
                result="passed",
                samples=37,
                rank="P",
                read_length=150,
                count_threshold=10,
                bacterial_phyla=len(tids),
                published_distribution_and_taxonomy_MD5_match=True,
                all_37_original_class_outputs_reproduced_exactly=True,
                all_original_report_taxonomies_match=True,
                all_sample_profiles_sum_to_100=True,
                zeros_included_in_all_37_sample_means=True,
                figure_uses_same_matrix_as_ranking=True,
                source_reports_unchanged_after_production_run=True,
                derived_report_incident_restored_exactly=True,
            ),
            indent=2,
        )
        + "\n"
    )
    write(
        "output_manifest.tsv",
        [
            dict(path=str(p.relative_to(OUT)), bytes=p.stat().st_size, sha256=sha(p))
            for p in sorted(OUT.rglob("*"))
            if p.is_file()
            and "__pycache__" not in str(p)
            and p.name != "output_manifest.tsv"
        ],
    )
    print("\n".join(lines[:11]))


def plot(samples, tids, names, abundance):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 10, "svg.fonttype": "none"})
    fig, ax = plt.subplots(figsize=(26, 10))
    bottom = [0.0] * len(samples)
    colors = (
        list(plt.cm.tab20.colors)
        + list(plt.cm.tab20b.colors)
        + list(plt.cm.tab20c.colors)
    )
    for i, t in enumerate(tids):
        vals = [r[t] / 100 for r in abundance]
        ax.bar(
            range(len(samples)),
            vals,
            bottom=bottom,
            width=0.8,
            label=names[t],
            color=colors[i % len(colors)],
        )
        bottom = [a + b for a, b in zip(bottom, vals)]
    assert all(math.isclose(x, 1, abs_tol=1e-12) for x in bottom)
    ax.set_xticks(range(len(samples)), samples, rotation=55, ha="right", fontsize=8)
    ax.set_ylim(0, 1)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_ylabel("Relative abundance within phylum-resolved Bacteria")
    ax.set_xlabel("Sample")
    ax.set_title(
        "Bacterial phylum composition — native Bracken P estimates", fontsize=16, pad=18
    )
    ax.legend(
        title="Bacterial phylum",
        bbox_to_anchor=(1.01, 1),
        loc="upper left",
        ncol=2,
        fontsize=8,
    )
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(
            OUT / "figures" / ("bracken_P_stacked_bar_bacteria_only." + ext),
            dpi=250,
            bbox_inches="tight",
        )
    plt.close(fig)


if __name__ == "__main__":
    main()
