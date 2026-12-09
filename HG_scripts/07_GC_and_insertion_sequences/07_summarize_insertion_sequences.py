#!/usr/bin/env python3
"""Summarize existing ISEScan 1.7.3 predictions for the final 73 BAC120 genomes.

Uses the original parsing, reproduction gate, complete/partial counts, assembled-Mb
normalization, genus/family comparisons excluding SPC0077, and plotting functions.
Requires the frozen ISEScan run directory (genome_inputs.tsv, runs/* predictions
and completion receipts), original SPC0077 baseline, Biopython and Matplotlib.
No software environment, genome preparation or scan scheduling is included.

Usage:
    python3 07_summarize_insertion_sequences.py \
        --run-dir /path/to/run_dir \
        --project-dir /path/to/project_dir \
        --bac120-dir /path/to/bac120_dir \
        --baseline-dir /path/to/baseline_dir \
        --isescan-environment /path/to/isescan_environment

Requirements:
    Python 3 and the scientific packages imported by this script.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Summarize existing ISEScan 1.7.3 predictions for the final 73 BAC120 genomes.')
    parser.add_argument("--run-dir", required=True, help='Existing run directory: reads saved inputs/results and writes summaries here.', metavar="PATH")
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--bac120-dir", required=True, help='Bac120 dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--baseline-dir", required=True, help='Baseline dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--isescan-environment", required=True, help='Isescan environment path.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.


# Paths are supplied by this script's command-line arguments.

import os
import sys
import csv
import json
import hashlib
import subprocess
import shutil
import time
import traceback
import statistics
import concurrent.futures
from pathlib import Path
from collections import Counter
from datetime import datetime, timezone
from Bio import SeqIO, Phylo

os.environ.update(
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    PYTHONNOUSERSITE="1",
)
O = _hg_Path(_cli.run_dir)
ROOT = _hg_Path(_cli.project_dir)
R = _hg_Path(_cli.bac120_dir)
OLD = _hg_Path(_cli.baseline_dir)
ENV = _hg_Path(_cli.isescan_environment)
WRAP = ENV / "bin/isescan.py"
SOURCE = R / "combined_manifest.tsv"
TREE = R / "tree/SPC0077_bac120.treefile"
THREADS = 8
WORKERS = 2
ENVV = dict(os.environ, PATH=str(ENV / "bin") + ":" + os.environ.get("PATH", ""))


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def js(p, obj):
    p = O / p
    t = p.with_suffix(p.suffix + ".tmp")
    t.write_text(json.dumps(obj, indent=2) + "\n")
    t.replace(p)


def write(p, rows, fields=None):
    rows = list(rows)
    fields = fields or list(rows[0])
    p = O / p
    t = p.with_suffix(p.suffix + ".tmp")
    with open(t, "w") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    t.replace(p)


def seqs(p):
    return {r.id: str(r.seq).upper() for r in SeqIO.parse(p, "fasta")}


def taskstate(gid):
    p = O / "runs" / gid / "status.json"
    return json.loads(p.read_text()) if p.exists() else dict(state="PENDING")


def output_paths(gid):
    w = O / "runs" / gid
    return (
        w,
        w / "input.fna",
        w / "results" / gid / "input.fna.tsv",
        w / "results" / gid / "input.fna.sum",
    )


def normalized(rows, seq):
    return Counter(
        (
            hashlib.sha256(seq[x["seqID"]].encode()).hexdigest(),
            x["family"],
            x["cluster"],
            int(x["isBegin"]),
            int(x["isEnd"]),
            int(x["orfBegin"]),
            int(x["orfEnd"]),
            x["strand"],
            x["type"],
        )
        for x in rows
    )






def old_prov():
    return json.loads((OLD / "provenance.json").read_text())["software"]["isescan.py"]






def check_baseline():
    w, inp, table, _ = output_paths("SPC0077")
    new = read(table) if table.exists() else []
    old = read(OLD / "raw/SPC0077/isescan/SPC0077/input.fna.tsv")
    a = normalized(old, seqs(OLD / "raw/SPC0077/input.fna"))
    b = normalized(new, seqs(inp))
    passed = (
        a == b and len(new) == 14 and Counter(x["type"] for x in new) == dict(c=6, p=8)
    )
    result = dict(
        verified=passed,
        original_total=14,
        original_complete=6,
        original_partial=8,
        new_total=len(new),
        new_type_counts=dict(Counter(x["type"] for x in new)),
        normalization="Contig nucleotide SHA256, family, cluster, IS and ORF coordinates, strand, complete/partial type; contig renaming ignored. Full prediction multiset must match.",
        missing_predictions=[
            dict(signature=list(k), count=v) for k, v in (a - b).items()
        ],
        additional_predictions=[
            dict(signature=list(k), count=v) for k, v in (b - a).items()
        ],
    )
    js(Path("SPC0077_reproduction.json"), result)
    return passed


def summarize(inputs, final=False):
    baseline = (
        json.loads((O / "SPC0077_reproduction.json").read_text())
        if (O / "SPC0077_reproduction.json").exists()
        else dict(verified=False)
    )
    rows = []
    details = []
    for meta in inputs:
        gid = meta["genome_id"]
        st = taskstate(gid)
        s = st["state"]
        row = dict(
            meta,
            run_status=s,
            total_IS_predictions="NA",
            complete_predictions="NA",
            partial_predictions="NA",
            IS_per_Mb="NA",
            complete_IS_per_Mb="NA",
            partial_IS_per_Mb="NA",
            IS_touching_contig_ends="NA",
            IS_within_100bp_of_contig_ends="NA",
            ORF_touching_contig_ends="NA",
            IS_family_counts_json="NA",
            result_path=str(output_paths(gid)[2]),
            log_path=str(O / "runs" / gid / "isescan.log"),
            error=st.get("error", ""),
        )
        if s == "COMPLETE":
            n = st["total"]
            den = meta["assembled_size_bp"] / 1e6
            _, inp, table, _ = output_paths(gid)
            ss = seqs(inp)
            hs = read(table) if table.exists() else []
            assert len(hs) == n
            edge = near = orfedge = 0
            for x in hs:
                L = len(ss[x["seqID"]])
                lo, hi = int(x["isBegin"]), int(x["isEnd"])
                e = lo == 1 or hi == L
                z = lo <= 100 or L - hi < 100
                o = int(x["orfBegin"]) <= 1 or int(x["orfEnd"]) >= L
                edge += e
                near += z
                orfedge += o
                details.append(
                    dict(
                        genome_id=gid,
                        accession=meta["accession"],
                        **x,
                        contig_length_bp=L,
                        touches_contig_end=e,
                        within_100bp_of_contig_end=z,
                        ORF_touches_contig_end=o,
                    )
                )
            row.update(
                total_IS_predictions=n,
                complete_predictions=st["complete"],
                partial_predictions=st["partial"],
                IS_per_Mb=n / den,
                complete_IS_per_Mb=st["complete"] / den,
                partial_IS_per_Mb=st["partial"] / den,
                IS_touching_contig_ends=edge,
                IS_within_100bp_of_contig_ends=near,
                ORF_touching_contig_ends=orfedge,
                IS_family_counts_json=json.dumps(st["family_counts"], sort_keys=True),
            )
        rows.append(row)
    families = sorted({x["family"] for x in details})
    for row in rows:
        counts = (
            json.loads(row["IS_family_counts_json"])
            if row["run_status"] == "COMPLETE"
            else None
        )
        for f in families:
            row["family_" + f] = counts.get(f, 0) if counts is not None else "NA"
    write("IS_summary_73.tsv", rows)
    if details:
        write("IS_predictions_all.tsv", details)
    states = Counter(x["run_status"] for x in rows)
    status = dict(
        state=(
            "COMPLETE"
            if final and states.get("COMPLETE", 0) == 73
            else "COMPLETE_WITH_FAILURES" if final else "RUNNING"
        ),
        updated_utc=now(),
        genomes=73,
        states=dict(states),
        SPC0077_reproduction_verified=baseline["verified"],
        comparison_ready=final and baseline["verified"],
        summary=str(O / "IS_summary_73.tsv"),
        figure=str(O / "IS_comparison.pdf"),
        report=str(O / "report.md"),
    )
    js(Path("status.json"), status)
    # All comparisons are gated on baseline reproduction and completion of scheduling.
    stats = []
    focus = next(r for r in rows if r["genome_id"] == "SPC0077")
    if final and baseline["verified"]:
        for subset in ["ZC4RG19", "JACDCH01"]:
            peers = [
                r for r in rows if r[subset + "_subset"] and r["genome_id"] != "SPC0077"
            ]
            good = [r for r in peers if r["run_status"] == "COMPLETE"]
            for metric in [
                "total_IS_predictions",
                "complete_predictions",
                "partial_predictions",
                "IS_per_Mb",
            ]:
                v = [float(r[metric]) for r in good]
                x = float(focus[metric])
                stats.append(
                    dict(
                        subset=subset,
                        SPC0077_excluded_from_reference=True,
                        metric=metric,
                        reference_genomes=len(peers),
                        successful_reference_genomes=len(v),
                        failed_or_incomplete=len(peers) - len(v),
                        median=statistics.median(v) if v else "NA",
                        minimum=min(v) if v else "NA",
                        maximum=max(v) if v else "NA",
                        SPC0077_value=x,
                        SPC0077_midrank_percentile=(
                            100
                            * (sum(z < x for z in v) + 0.5 * sum(z == x for z in v))
                            / len(v)
                            if v
                            else "NA"
                        ),
                    )
                )
        write("subset_comparisons.tsv", stats)
    make_figure_report(rows, stats, status, baseline)
    return status


def make_figure_report(rows, stats, status, baseline):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    if not status["comparison_ready"]:
        for ax in axs:
            ax.set_axis_off()
        axs[0].text(0.05, 0.65, "ISEScan comparison pending", fontsize=15)
        axs[0].text(
            0.05,
            0.35,
            "SPC0077 reproduction: "
            + str(baseline["verified"])
            + "\nCompleted genomes: "
            + str(status["states"].get("COMPLETE", 0))
            + "/73\nFailed runs: "
            + str(status["states"].get("FAILED", 0)),
            fontsize=12,
        )
        axs[1].text(
            0.05,
            0.4,
            "No comparative interpretation until\nSPC0077 reproduces the original output\nand genome scheduling is complete.",
            fontsize=12,
        )
    else:
        focus = next(r for r in rows if r["genome_id"] == "SPC0077")
        for ax, metric, title in zip(
            axs,
            ["total_IS_predictions", "IS_per_Mb"],
            ["IS predictions per genome", "IS predictions per assembled Mb"],
        ):
            groups = [
                [
                    float(r[metric])
                    for r in rows
                    if r["genome_id"] != "SPC0077"
                    and r["run_status"] == "COMPLETE"
                    and r[sub + "_subset"]
                ]
                for sub in ["ZC4RG19", "JACDCH01"]
            ]
            for pos, v in enumerate(groups, 1):
                if v:
                    ax.boxplot(
                        [v],
                        positions=[pos],
                        widths=0.45,
                        showfliers=False,
                        medianprops=dict(
                            color="#777777", linestyle="--", linewidth=1.5
                        ),
                    )
                    ax.scatter(
                        [pos + (i % 9 - 4) * 0.025 for i in range(len(v))],
                        v,
                        s=12,
                        color="#777",
                        alpha=0.6,
                    )
            ax.axhline(float(focus[metric]), color="#7B3294", lw=1.5, label="SPC0077")
            ax.set_xticks(
                [1, 2],
                [f"ZC4RG19\n(n={len(groups[0])})", f"JACDCH01\n(n={len(groups[1])})"],
            )
            ax.set_title(title)
            ax.set_ylabel(
                "Predicted IS count"
                if metric == "total_IS_predictions"
                else "Predictions / assembled Mb"
            )
            ax.legend(fontsize=8)
        fig.suptitle(
            "ISEScan 1.7.3 — complete + partial predictions; SPC0077 excluded from peer distributions"
        )
    for ext in ["pdf", "png", "svg"]:
        fig.savefig(O / ("IS_comparison." + ext), dpi=180)
    plt.close(fig)
    lines = [
        "# ISEScan comparison of the final BAC120 genomes",
        "",
        f'Workflow state: **{status["state"]}**. Completed: {status["states"].get("COMPLETE",0)}/73; failed: {status["states"].get("FAILED",0)}.',
        "",
        f'SPC0077 reproduction verified: **{baseline["verified"]}**. Original result: 14 predictions, 6 complete and 8 partial. Prediction-level comparison uses nucleotide-identified contigs, IS family/cluster, IS and ORF positions, strand and complete/partial type; renamed contigs are not treated as different sequences.',
        "",
        f"Inputs: `{SOURCE}`; final BAC120 tree: `{TREE}`. All 73 retained manifest IDs are matched exactly to tree tips and FASTA hashes, assembled sizes and contig counts are checked. Assembly-quality estimates and GTDB taxonomy are copied from the frozen manifest.",
        "",
        f"Original command: `{WRAP} --seqfile ORIGINAL_INPUT --output ORIGINAL_OUTPUT --nthread 8`. The same wrapper, environment, packaged pHMM/reference files and default parameters are used; `--removeShortIS` is omitted so both complete and partial predictions are retained. FragGeneScan uses -w 0 -t illumina_5 -p 8. See `original_provenance.json`, `versions.json`, `software_checksums.tsv` and each genome’s `runs/ID/status.json` and `isescan.log` for exact paths, versions, hashes and commands. At most two genomes run concurrently (eight threads each).",
        "",
        "The summary includes successful zeros. Pending, running and failed counts are NA, never zero. Successful completion requires a zero process exit, the ISEScan end marker, both HMMER # [ok] records, and consistent prediction/summary files. A no-table zero is accepted only for a documented no-significant-hit path after both searches complete. End-touching predictions have isBegin=1 or isEnd=contig length; the additional near-end column uses distance<100bp. ORF-end contacts are counted separately. Per-Mb densities use assembled FASTA size; completeness is not used to extrapolate missing IS copies.",
        "",
    ]
    if stats:
        lines += [
            "## Comparisons",
            "",
            "SPC0077 is excluded from both reference subsets. The genus subset is nested within the family subset, so these are not independent comparisons. Failed/incomplete runs are excluded, with denominators reported. Percentile = 100 × (number of peer values below SPC0077 + half of tied peer values) / successful peers.",
            "",
            "| Subset | Metric | Successful peers | Median | Range | SPC0077 | Percentile |",
            "|---|---|---:|---:|---|---:|---:|",
        ]
        for r in stats:
            lines.append(
                f'| {r["subset"]} | {r["metric"]} | {r["successful_reference_genomes"]} | {r["median"]} | {r["minimum"]}–{r["maximum"]} | {r["SPC0077_value"]:.3f} | {r["SPC0077_midrank_percentile"]} |'
            )
    else:
        lines += [
            "**Comparisons are pending.** The figure is a progress placeholder until SPC0077 reproduces and scheduling completes. No median or percentile is inferred from unfinished runs."
        ]
    lines += [
        "",
        "Genome fragmentation, assembly completeness, contamination and contig-end truncation can affect counts and partial-call fractions. These are raw predictions under one consistent pipeline, not confirmed transposition events. **Genome-wide IS abundance does not establish nifHDK mobility, physical linkage to an IS, or horizontal transfer.**",
        "",
        "Deliverables: `IS_summary_73.tsv`, `IS_comparison.pdf` (also PNG/SVG), and this report. `IS_predictions_all.tsv`, `subset_comparisons.tsv`, per-genome raw outputs and the reproduction check retain supporting evidence. Original genomes, bins and previous results are unchanged.",
    ]
    (O / "report.md").write_text("\n".join(lines) + "\n")




def main():
    """Summarize the frozen run, without running ISEScan or preparing genomes."""
    inputs = read(O / "genome_inputs.tsv")
    # The original prepare() returned typed records; restore those TSV field types.
    for row in inputs:
        row["assembled_size_bp"] = int(row["assembled_size_bp"])
        row["contig_count"] = int(row["contig_count"])
        for key in ("ZC4RG19_subset", "JACDCH01_subset"):
            assert row[key] in ("True", "False")
            row[key] = row[key] == "True"
    assert len(inputs) == 73
    assert check_baseline(), "Existing SPC0077 predictions must reproduce the original baseline"
    summarize(inputs, final=True)

if __name__ == "__main__":
    main()
