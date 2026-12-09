#!/usr/bin/env python3
"""Prepare exact hosts, extract missing BAC120 markers, infer the matched-host genome
    tree and run supported shared-tip topology comparisons.

Usage:
    python3 06_run_matched_genomes.py \
        --tools-dir /path/to/tools_dir \
        --output-dir /path/to/output_dir \
        --phylogeny-dir /path/to/phylogeny_dir \
        --project-dir /path/to/project_dir \
        --genome-phylogeny-dir /path/to/genome_phylogeny_dir \
        --bac120-dir /path/to/bac120_dir \
        --broad-tree-dir /path/to/broad_tree_dir \
        --gtdb-database /path/to/gtdb_database \
        --review-dir /path/to/review_dir \
        --catalog-taxonomy /path/to/catalog_taxonomy.tsv

Requirements:
    Local 06_prepare_hosts.py/06_compare_topologies.py with Biopython/Matplotlib, GTDB-Tk and
    r226 data, Prodigal, HMMER, IQ-TREE; reviewed nif datasets and exact host genomes
    plus compatible saved BAC120 alignments.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Prepare exact hosts, extract missing BAC120 markers, infer the matched-host genome     tree and run supported shared-tip topology comparisons.')
    parser.add_argument("--tools-dir", required=True, help='Tools dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--iqtree", default='iqtree', help='Iqtree path.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--phylogeny-dir", required=True, help='Phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--genome-phylogeny-dir", required=True, help='Genome phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--bac120-dir", required=True, help='Bac120 dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--broad-tree-dir", required=True, help='Broad tree dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--gtdb-database", required=True, help='Gtdb database path.', metavar="PATH")
    parser.add_argument("--review-dir", required=True, help='Review dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--catalog-taxonomy", required=True, help="Catalog taxonomy TSV used in the comparison.", metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.


# Paths are supplied by this script's command-line arguments.

import importlib as _script_imports
_shared_paths = _script_imports.import_module('06_prepare_hosts')
_shared_paths.configure(_cli)
import importlib as _script_imports
_imported_module = _script_imports.import_module('06_prepare_hosts')
globals().update({name: getattr(_imported_module, name) for name in getattr(_imported_module, "__all__", [key for key in vars(_imported_module) if not key.startswith("_")])})
import subprocess
import os
import sys
import shlex

BIN = _hg_Path(_cli.tools_dir)
IQ = _hg_Path(_cli.iqtree)
ENV = dict(
    os.environ,
    GTDBTK_DATA_PATH=str(DB),
    PYTHONNOUSERSITE="1",
    OMP_NUM_THREADS="8",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
)
ENV["PATH"] = str(BIN) + ":/usr/bin:/bin"


def status(stage, **kwargs):
    print(stage, kwargs, flush=True)
    (OUT / "status.json").write_text(
        json.dumps(
            dict(stage=stage, utc=datetime.now(timezone.utc).isoformat(), **kwargs),
            indent=2,
        )
        + "\n"
    )


def command(cmd, name):
    cmd = list(map(str, cmd))
    ep = OUT / "logs" / (name + ".execution.json")
    rec = dict(
        command=cmd, start_utc=datetime.now(timezone.utc).isoformat(), status="running"
    )
    ep.write_text(json.dumps(rec, indent=2) + "\n")
    with (OUT / "commands.sh").open("a") as f:
        f.write(
            shlex.join(cmd)
            + " > "
            + shlex.quote(str(OUT / "logs" / (name + ".log")))
            + " 2>&1\n"
        )
    start = time.time()
    # GTDB-Tk needs its isolated Python 3.8 environment; review scripts use the
    # working analysis interpreter and its installed Biopython/plotting packages.
    runtime_env = (
        ENV
        if cmd[0] == str(BIN / "gtdbtk")
        else dict(
            os.environ,
            OMP_NUM_THREADS="8",
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
        )
    )
    with (OUT / "logs" / (name + ".log")).open("w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, env=runtime_env)
    rec.update(
        status="complete" if r.returncode == 0 else "failed",
        returncode=r.returncode,
        seconds=time.time() - start,
    )
    ep.write_text(json.dumps(rec, indent=2) + "\n")
    if r.returncode:
        raise RuntimeError((name, r.returncode))


def main():
    status("resolving_exact_hosts")
    command(
        [sys.executable, Path(__file__).resolve().parent / "06_prepare_hosts.py", *['--output-dir', str(_cli.output_dir), '--phylogeny-dir', str(_cli.phylogeny_dir), '--project-dir', str(_cli.project_dir), '--genome-phylogeny-dir', str(_cli.genome_phylogeny_dir), '--bac120-dir', str(_cli.bac120_dir), '--broad-tree-dir', str(_cli.broad_tree_dir), '--gtdb-database', str(_cli.gtdb_database), '--review-dir', str(_cli.review_dir)]],
        "prepare_hosts",
    )
    hosts = read(OUT / "host_mapping.tsv")
    summary = json.loads((OUT / "preparation_summary.json").read_text())
    status(
        "identifying_missing_BAC120",
        new_genomes=summary["fresh_marker_extractions"],
        reused=summary["reused_BAC120_rows"],
    )
    versions = {}
    for name, cmd in [
        ("GTDB-Tk", [BIN / "gtdbtk", "--version"]),
        ("IQ-TREE", [IQ, "--version"]),
        ("Prodigal", [BIN / "prodigal", "-v"]),
        ("HMMER", [BIN / "hmmalign", "-h"]),
    ]:
        p = subprocess.run(list(map(str, cmd)), capture_output=True, text=True, env=ENV)
        versions[name] = (p.stdout + p.stderr).strip()
    (OUT / "software_versions.json").write_text(json.dumps(versions, indent=2) + "\n")
    fresh = {}
    markerqc = {}
    if summary["fresh_marker_extractions"]:
        expected = {
            line.split("\t")[1]
            for line in (OUT / "gtdb_batch.tsv").read_text().splitlines()
        }
        mp = OUT / "identify/identify/gtdbtk.bac120.markers_summary.tsv"
        existing = {r["name"] for r in read(mp)} if mp.exists() else set()
        if not expected <= existing:
            command(
                [
                    BIN / "gtdbtk",
                    "identify",
                    "--batchfile",
                    OUT / "gtdb_batch.tsv",
                    "--out_dir",
                    OUT / "identify",
                    "--cpus",
                    "8",
                    "--write_single_copy_genes",
                ],
                "gtdb_identify",
            )
        status("aligning_new_BAC120")
        ap = OUT / "gtdb_align/align/gtdbtk.bac120.user_msa.fasta.gz"
        aligned = set(seqs(ap)) if ap.exists() else set()
        if not expected <= aligned:
            command(
                [
                    BIN / "gtdbtk",
                    "align",
                    "--identify_dir",
                    OUT / "identify",
                    "--out_dir",
                    OUT / "gtdb_align",
                    "--skip_gtdb_refs",
                    "--min_perc_aa",
                    "0",
                    "--cpus",
                    "8",
                ],
                "gtdb_align",
            )
        fresh = {
            k: str(v.seq).upper()
            for k, v in seqs(
                OUT / "gtdb_align/align/gtdbtk.bac120.user_msa.fasta.gz"
            ).items()
        }
        markerqc = {
            r["name"]: r
            for r in read(OUT / "identify/identify/gtdbtk.bac120.markers_summary.tsv")
        }
    reused = {
        k: str(v.seq).upper()
        for k, v in seqs(OUT / "alignments/reused_BAC120.faa").items()
    }
    assert not (set(fresh) & set(reused))
    combined = dict(reused, **fresh)
    QC = []
    included = []
    missing = []
    for h in hosts:
        tip = h["genome_tip_id"]
        s = combined.get(tip, "")
        if not s or not any(c not in "-.X?" for c in s):
            h["availability"] = "missing"
            h["missing_reason"] = h["missing_reason"] or "no_usable_BAC120_alignment"
            missing.append(h)
            continue
        assert len(s) == 5036, (tip, len(s))
        bad = set(s) - set("ACDEFGHIKLMNPQRSTVWYBXZ-.?")
        assert not bad, (tip, bad)
        occ = sum(c not in "-.X?" for c in s) / len(s)
        h["BAC120_source"] = (
            h["BAC120_source"] or "new_GTDBTK_r226_identify_and_hmmalign"
        )
        h["BAC120_occupancy"] = occ
        h["BAC120_alignment_sha256"] = hashlib.sha256(s.encode()).hexdigest()
        h["BAC120_low_occupancy_flag"] = occ < 0.5
        qc = markerqc.get(tip, {})
        if not qc and h.get("BAC120_marker_QC_json"):
            qc = json.loads(h["BAC120_marker_QC_json"])
        QC.append(
            dict(
                genome_tip_id=tip,
                gene_tip_id=h["gene_tip_id"],
                columns=5036,
                non_gap_non_unknown_aa=sum(c not in "-.X?" for c in s),
                occupancy=occ,
                low_occupancy_flag=occ < 0.5,
                source=h["BAC120_source"],
                marker_QC_json=json.dumps(qc),
                note="Low occupancy flagged; no occupancy-driven tip deletion. Canonical MSA rows do not expose per-marker copy counts.",
            )
        )
        included.append(h)
    required = {
        "SPC0077",
        "SPC0093",
        "SPC0095",
        "SPC0108",
        "SPC0150",
        "SPC0154",
        "SPC0170",
        "SPC0183",
        "SPC0189",
    }
    assert required <= {
        h["genome_tip_id"] for h in included
    }, "A requested local host is missing; inspect rather than silently proceed."
    assert len({h["genome_tip_id"] for h in included}) == len(included)
    with (OUT / "alignments/matched_BAC120.faa").open("w") as f:
        for h in included:
            f.write(
                ">" + h["genome_tip_id"] + "\n" + combined[h["genome_tip_id"]] + "\n"
            )
    write("host_mapping.tsv", hosts)
    write("included_hosts.tsv", included)
    write("missing_hosts.tsv", missing, list(hosts[0]))
    write("BAC120_QC.tsv", QC)
    # Canonical mask partitions are recorded for marker accounting; inference uses the established unpartitioned BAC120 supermatrix.
    info = read(
        OLD / "align_bac120/align/intermediate_results/gtdbtk.bac120.marker_info.tsv"
    )
    mask = (DB / "masks/gtdb_r226_bac120.mask").read_text().strip()
    full = 0
    masked = 0
    parts = []
    for r in info:
        L = int(r["Length (bp)"])
        n = mask[full : full + L].count("1")
        parts.append(
            dict(
                marker=r["Marker ID"],
                name=r["Name"],
                full_profile_start=full + 1,
                full_profile_end=full + L,
                masked_start=masked + 1,
                masked_end=masked + n,
                masked_columns=n,
            )
        )
        full += L
        masked += n
    assert len(parts) == 120 and full == 41084 and masked == 5036
    write("BAC120_marker_boundaries.tsv", parts)
    status("inferring_matched_genome_tree", tips=len(included), columns=5036)
    command(
        [
            IQ,
            "-s",
            OUT / "alignments/matched_BAC120.faa",
            "-st",
            "AA",
            "-m",
            "MFP",
            "--merit",
            "BIC",
            "-B",
            "1000",
            "--alrt",
            "1000",
            "--bnni",
            "-keep-ident",
            "-T",
            "8",
            "--seed",
            "3752026",
            "--prefix",
            OUT / "trees/matched_BAC120",
        ],
        "matched_BAC120_iqtree",
    )
    status("comparing_shared_topologies")
    command(
        [sys.executable, Path(__file__).resolve().parent / "06_compare_topologies.py", *['--output-dir', str(_cli.output_dir), '--phylogeny-dir', str(_cli.phylogeny_dir), '--project-dir', str(_cli.project_dir), '--genome-phylogeny-dir', str(_cli.genome_phylogeny_dir), '--bac120-dir', str(_cli.bac120_dir), '--broad-tree-dir', str(_cli.broad_tree_dir), '--gtdb-database', str(_cli.gtdb_database), '--review-dir', str(_cli.review_dir)], "--catalog-taxonomy", _cli.catalog_taxonomy],
        "compare_topologies",
    )
    original = json.loads((OUT / "protected_input_hashes.json").read_text())
    assert all(sha(p) == h for p, h in original.items())
    status("complete", matched_hosts=len(included), missing_hosts=len(missing))


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        status("failed", error=repr(e))
        raise
