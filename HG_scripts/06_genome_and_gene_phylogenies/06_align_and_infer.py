#!/usr/bin/env python3
"""Align and trim reviewed nif proteins, build validated concatenations/partitions,
    infer sequential IQ-TREE phylogenies, and generate tree summaries and QC outputs.

Usage:
    python3 06_align_and_infer.py \
        --output-dir /path/to/output_dir \
        --phylogeny-dir /path/to/phylogeny_dir \
        --input-dir /path/to/input_dir \
        --tools-dir /path/to/tools_dir

Requirements:
    Biopython, NumPy, Matplotlib, configured MAFFT/trimAl/IQ-TREE;
    preliminary_nifHDK_dataset protein FASTAs/manifests and local 06_summarize_trees.py.
    Existing CPU limits, seeds and inference options are retained.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Align and trim reviewed nif proteins, build validated concatenations/partitions,     infer sequential IQ-TREE phylogenies, and generate tree summaries and QC outputs.')
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--phylogeny-dir", required=True, help='Phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--input-dir", required=True, help='Directory containing the original input files and their recorded relative names.', metavar="PATH")
    parser.add_argument("--tools-dir", required=True, help='Tools dir with the original workflow files.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.


# Paths are supplied by this script's command-line arguments.

from pathlib import Path
from datetime import datetime, timezone
import csv
import json
import hashlib
import subprocess
import time
import os
import shlex
import re
import sys
from Bio import SeqIO

OUT = _hg_Path(_cli.output_dir)
BASE = _hg_Path(_cli.phylogeny_dir)
INPUT = _hg_Path(_cli.input_dir)
BIN = _hg_Path(_cli.tools_dir)
GENES = ["nifH", "nifD", "nifK"]
CPUS = min(8, len(os.sched_getaffinity(0)))
SEED = 3752026
for d in ["alignments", "datasets", "trees", "logs", "figures"]:
    (OUT / d).mkdir(exist_ok=True)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p):
    with Path(p).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rows, fields=None):
    with (OUT / name).open("w") as f:
        w = csv.DictWriter(
            f, fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


checks = []


def check(name, ok):
    checks.append(dict(check=name, passed=bool(ok)))
    write("workflow_validation.tsv", checks)
    assert ok, name


def status(stage, **kw):
    (OUT / "status.json").write_text(
        json.dumps(
            dict(stage=stage, time_utc=datetime.now(timezone.utc).isoformat(), **kw),
            indent=2,
        )
        + "\n"
    )
    print(stage, kw, flush=True)


def command(cmd, name, stdout=None):
    rec = dict(
        command=cmd,
        shell_display=shlex.join(cmd),
        started_utc=datetime.now(timezone.utc).isoformat(),
        status="running",
    )
    ep = OUT / "logs" / (name + ".execution.json")
    ep.write_text(json.dumps(rec, indent=2) + "\n")
    with (OUT / "commands.sh").open("a") as f:
        f.write(
            shlex.join(cmd)
            + ((" > " + shlex.quote(str(stdout))) if stdout else "")
            + "\n"
        )
    start = time.time()
    with (OUT / "logs" / (name + ".stderr.log")).open("w") as err:
        with Path(stdout or OUT / "logs" / (name + ".stdout.log")).open("w") as output:
            result = subprocess.run(
                cmd,
                stdout=output,
                stderr=err,
                env=dict(os.environ, OMP_NUM_THREADS=str(CPUS)),
            )
    rec.update(
        status="complete" if result.returncode == 0 else "failed",
        returncode=result.returncode,
        seconds=time.time() - start,
    )
    ep.write_text(json.dumps(rec, indent=2) + "\n")
    if result.returncode:
        raise RuntimeError((name, result.returncode))


def fasta(p):
    rr = list(SeqIO.parse(p, "fasta"))
    assert len(rr) == len({r.id for r in rr})
    return {r.id: str(r.seq) for r in rr}


def save(p, seqs, order):
    with p.open("w") as f:
        for tip in order:
            f.write(">" + tip + "\n" + seqs[tip] + "\n")


def main():
    status("validating_inputs")
    source_hashes = {str(p): sha(p) for p in sorted(INPUT.rglob("*")) if p.is_file()}
    (OUT / "input_file_hashes.json").write_text(
        json.dumps(source_hashes, indent=2) + "\n"
    )
    manifest = read(INPUT / "final_tip_manifest.tsv")
    order = [r["final_tip_id"] for r in manifest]
    check("23_unique_manifest_tips", len(order) == len(set(order)) == 23)
    proteins = {g: fasta(INPUT / (g + ".faa")) for g in GENES}
    for g in GENES:
        check(g + "_exact_tip_set", set(proteins[g]) == set(order))
        check(
            g + "_manifest_hashes",
            all(
                hashlib.sha256(proteins[g][r["final_tip_id"]].encode()).hexdigest()
                == r[g + "_sequence_sha256"]
                for r in manifest
            ),
        )
    check(
        "SPC0077_explicit_identifier",
        "SPC0077_associated_nif_locus" in order and "SPC0077" not in order,
    )
    spc = next(
        r for r in manifest if r["final_tip_id"] == "SPC0077_associated_nif_locus"
    )
    check(
        "SPC0077_hold_and_composition_preserved",
        spc["source_primary_HDK_eligible"] == "False"
        and spc["composition_flags"] == "nifK",
    )
    write("tip_manifest.tsv", manifest)
    labels = []
    for r in manifest:
        accessions = [r["system_id"].split(":")[0]] + [
            a
            for a in r["source_genome_id"].split(";")
            if re.fullmatch(r"GC[AF]_\d+\.\d+", a)
        ]
        label = (
            r["final_tip_id"]
            if r["tip_type"] != "reference"
            else r["display_label"] + " [" + "; ".join(accessions) + "]"
        )
        labels.append(
            dict(
                tip_id=r["final_tip_id"],
                display_label=label,
                tip_type=r["tip_type"],
                eligibility_caveats=r["eligibility_caveats"],
                H_subtype_status=r["H_subtype_status"],
            )
        )
    write("tip_labels.tsv", labels)
    versions = {}
    for binary, args in [
        ("mafft", ["--version"]),
        ("trimal", ["--version"]),
        ("iqtree", ["--version"]),
    ]:
        p = subprocess.run([str(BIN / binary)] + args, capture_output=True, text=True)
        versions[binary] = (p.stdout + p.stderr).strip()
    (OUT / "software_versions.json").write_text(json.dumps(versions, indent=2) + "\n")
    check("cpu_limit", 1 <= CPUS <= 8)
    trimmed = {}
    occupancy = []
    summary = []
    columns = []
    warnings = []
    for g in GENES:
        status("aligning", gene=g)
        raw = OUT / "alignments" / (g + ".raw.faa")
        trim = OUT / "alignments" / (g + ".trimmed.faa")
        command(
            [
                str(BIN / "mafft"),
                "--auto",
                "--thread",
                str(CPUS),
                str(INPUT / (g + ".faa")),
            ],
            g + ".mafft",
            raw,
        )
        aln = fasta(raw)
        L = len(aln[order[0]])
        check(
            g + "_raw_alignment_integrity",
            set(aln) == set(order)
            and len(set(map(len, aln.values()))) == 1
            and all(aln[t].replace("-", "") == proteins[g][t] for t in order),
        )
        command(
            [
                str(BIN / "trimal"),
                "-in",
                str(raw),
                "-out",
                str(trim),
                "-automated1",
                "-colnumbering",
            ],
            g + ".trimal",
        )
        ta = fasta(trim)
        T = len(ta[order[0]])
        text = (OUT / "logs" / (g + ".trimal.stdout.log")).read_text()
        match = re.search(r"#ColumnsMap\s*([^\n]+)", text)
        assert match, ("missing trimAl columns map", text[:400])
        keep = [int(n) for n in re.findall(r"\d+", match.group(1))]
        check(
            g + "_trim_columns_and_all_tips",
            set(ta) == set(order)
            and len(set(map(len, ta.values()))) == 1
            and len(keep) == T
            and T > 0
            and all("".join(aln[t][i] for i in keep) == ta[t] for t in order),
        )
        trimmed[g] = ta
        for j, i in enumerate(keep, 1):
            columns.append(
                dict(gene=g, trimmed_column_1based=j, raw_column_1based=i + 1)
            )
        coloccup = [sum(aln[t][i] != "-" for t in order) / 23 for i in range(L)]
        for tip in order:
            non = sum(c != "-" for c in aln[tip])
            ret = sum(c != "-" for c in ta[tip])
            row = dict(
                gene=g,
                tip_id=tip,
                raw_columns=L,
                trimmed_columns=T,
                original_protein_aa=len(proteins[g][tip]),
                raw_non_gap_aa=non,
                trimmed_non_gap_aa=ret,
                raw_occupancy=non / L,
                trimmed_occupancy=ret / T,
                retained_protein_fraction=ret / len(proteins[g][tip]),
            )
            occupancy.append(row)
            flags = []
            if non / L < 0.7:
                flags.append("raw_occupancy_below_70pct")
            if ret / T < 0.7:
                flags.append("trimmed_occupancy_below_70pct")
            if ret / len(proteins[g][tip]) < 0.7:
                flags.append("retained_protein_fraction_below_70pct")
            runs = [len(x) for x in re.findall("-+", ta[tip].strip("-"))]
            if max(runs, default=0) >= 30:
                flags.append("internal_gap_run_ge_30aa")
            if flags:
                warnings.append(
                    dict(
                        gene=g,
                        tip_id=tip,
                        warning=";".join(flags),
                        action="retained_unchanged;inspect_alignment",
                    )
                )
        summary.append(
            dict(
                gene=g,
                tips=23,
                raw_columns=L,
                trimmed_columns=T,
                retained_column_fraction=T / L,
                raw_columns_below_50pct_occupancy=sum(v < 0.5 for v in coloccup),
                trim_criterion="trimAl -automated1",
            )
        )
    write("alignment_summary.tsv", summary)
    write("per_tip_occupancy.tsv", occupancy)
    write("trimmed_column_mapping.tsv", columns)
    write("alignment_warnings.tsv", warnings, ["gene", "tip_id", "warning", "action"])
    # Gap occupancy heatmaps make tip and block patterns directly inspectable.
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    for g in GENES:
        for suffix in ["raw", "trimmed"]:
            a = fasta(OUT / "alignments" / (g + "." + suffix + ".faa"))
            fig, ax = plt.subplots(figsize=(17, 10))
            ax.imshow(
                np.array([[c != "-" for c in a[t]] for t in order]),
                aspect="auto",
                interpolation="nearest",
                cmap="Blues",
                vmin=0,
                vmax=1,
            )
            ax.set_yticks(range(23), order, fontsize=8)
            ax.set_xlabel("Alignment column (0-based image index)")
            ax.set_title(
                g
                + " "
                + suffix
                + " alignment: blue = amino acid, white = gap; all 23 tips retained"
            )
            fig.tight_layout()
            fig.savefig(OUT / "figures" / (g + "." + suffix + ".occupancy.svg"))
            plt.close(fig)
    datasets = {g: OUT / "alignments" / (g + ".trimmed.faa") for g in GENES}
    partitions = []
    for name, genes in [("HDK", GENES), ("HD", ["nifH", "nifD"])]:
        seq = {t: "".join(trimmed[g][t] for g in genes) for t in order}
        path = OUT / "datasets" / (name + ".faa")
        save(path, seq, order)
        datasets[name] = path
        start = 1
        lines = []
        for g in genes:
            end = start + len(trimmed[g][order[0]]) - 1
            lines.append(f"AA, {g} = {start}-{end}")
            partitions.append(
                dict(
                    dataset=name,
                    gene=g,
                    start_1based=start,
                    end_1based=end,
                    columns=end - start + 1,
                )
            )
            check(
                name + "_" + g + "_exact_partition",
                all(seq[t][start - 1 : end] == trimmed[g][t] for t in order),
            )
            start = end + 1
        (OUT / "datasets" / (name + ".partitions.nex")).write_text(
            "#nexus\nbegin sets;\n"
            + "".join(
                f"  charset {g} = "
                + next(
                    f'{r["start_1based"]}-{r["end_1based"]}'
                    for r in partitions
                    if r["dataset"] == name and r["gene"] == g
                )
                + ";\n"
                for g in genes
            )
            + "end;\n"
        )
        (OUT / "datasets" / (name + ".partitions.txt")).write_text(
            "\n".join(lines) + "\n"
        )
        check(
            name + "_all23_and_partitions_cover_alignment",
            set(fasta(path)) == set(order) and len(seq[order[0]]) == start - 1,
        )
    write("partition_boundaries.tsv", partitions)
    for name in ["HDK", "nifH", "nifD", "nifK", "HD"]:
        status("inferring", dataset=name, cpus=CPUS)
        cmd = [
            str(BIN / "iqtree"),
            "-s",
            str(datasets[name]),
            "-st",
            "AA",
            "-m",
            "MFP",
            "--merit",
            "BIC",
        ]
        if name in ["HDK", "HD"]:
            cmd += ["-p", str(OUT / "datasets" / (name + ".partitions.nex"))]
        cmd += [
            "-B",
            "1000",
            "--alrt",
            "1000",
            "--bnni",
            "-keep-ident",
            "-T",
            str(CPUS),
            "--seed",
            str(SEED),
            "--prefix",
            str(OUT / "trees" / name),
        ]
        command(cmd, name + ".iqtree")
        check(
            name + "_treefile_exists", (OUT / "trees" / (name + ".treefile")).exists()
        )
    check(
        "all_original_input_files_unchanged",
        all(sha(p) == h for p, h in source_hashes.items()),
    )
    status("summarizing")
    command(
        [sys.executable, str(Path(__file__).resolve().parent / "06_summarize_trees.py")],
        "summarize",
    )
    status("complete", datasets=["HDK", "nifH", "nifD", "nifK", "HD"])


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        status("failed", error=repr(e))
        raise
