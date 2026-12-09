"""Run the GToTree bacterial marker workflow on the matched genome set, infer an IQ-
    TREE phylogeny and generate marker-QC and BAC120-comparison outputs.

Usage:
    python3 06_gtotree_pipeline.py \
        --output-dir /path/to/output_dir \
        --bac120-dir /path/to/bac120_dir \
        --gtotree-dir /path/to/gtotree_dir \
        --bacteria-hmm /path/to/bacteria_hmm

Requirements:
    GToTree and its NumPy/pandas/Biopython environment, Prodigal, HMMER, MUSCLE, trimAl,
    GNU parallel, IQ-TREE and git; configured Bacteria HMM resource and prior BAC120
    genome manifest/FASTAs. 06_plot_gtotree.py requires Matplotlib and Biopython.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Run the GToTree bacterial marker workflow on the matched genome set, infer an IQ-     TREE phylogeny and generate marker-QC and BAC120-comparison outputs.')
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--bac120-dir", required=True, help='Bac120 dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--gtotree-dir", required=True, help='Gtotree dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--tool-python", default=_hg_sys.executable, help='Tool python path.', metavar="PATH")
    parser.add_argument("--iqtree", default='iqtree2', help='Iqtree path.', metavar="PATH")
    parser.add_argument("--bacteria-hmm", required=True, help='Bacteria hmm path.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.
CONFIG_REFERENCE_RESOURCE_1 = _cli.bacteria_hmm




# Paths are supplied by this script's command-line arguments.

from pathlib import Path
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import traceback
from datetime import datetime, timezone

R = _hg_Path(_cli.output_dir)
OLD = _hg_Path(_cli.bac120_dir)
GTT = _hg_Path(_cli.gtotree_dir)
PY = _cli.tool_python
IQ = _cli.iqtree
CARRIERS = {
    "REL_GCA_000013345.1",
    "REL_GCA_000018005.1",
    "REL_GCA_000058485.1",
    "REL_GCA_021795215.1",
}
os.environ.update(
    PATH=f"{R}/local_bin:/home/juneq/.conda/envs/hmm/bin:{GTT}/bin:"
    + os.environ["PATH"],
    PYTHONNOUSERSITE="1",
    OMP_NUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
    GToTree_HMM_dir=str(R / "resources") + "/",
    GTDB_dir=str(R / "unused_GTDB") + "/",
)
os.chdir(R)
cpus = sorted(os.sched_getaffinity(0))[:8]
os.sched_setaffinity(0, cpus)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rs, fields):
    with open(p, "w") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rs)


def status(stage, **kw):
    d = dict(stage=stage, utc=datetime.now(timezone.utc).isoformat(), **kw)
    (R / "status.json").write_text(json.dumps(d, indent=2) + "\n")
    print(stage, kw, flush=True)


def run(cmd, log):
    with (R / "logs/commands.jsonl").open("a") as f:
        f.write(json.dumps(list(map(str, cmd))) + "\n")
    print("RUN", cmd, flush=True)
    with (R / "logs" / log).open("w") as f:
        subprocess.run(
            list(map(str, cmd)), stdout=f, stderr=subprocess.STDOUT, check=True
        )


try:
    status("verifying_local_inputs", cpus=cpus)
    rs = [x for x in rows(OLD / "genome_manifest.tsv") if x["decision"] == "retained"]
    assert len(rs) == 73 and len({x["query_id"] for x in rs}) == 73
    assert {"SPC0077"} | CARRIERS <= {x["query_id"] for x in rs}
    screen = {x["genome_id"]: x for x in rows(OLD / "nif_screening.tsv")}
    selected = {
        g for g, v in screen.items() if v["screen_status"] == "all_three_detected"
    }
    assert selected == CARRIERS | {"SPC0077"}, selected
    (R / "genomes").mkdir(exist_ok=True)
    manifest = []
    for m in rs:
        p = Path(m["fasta_path"])
        assert p.is_file()
        actual = sha(p)
        assert actual == m["sha256"], m["query_id"]
        dest = R / "genomes" / f"{m['query_id']}.fna"
        if not dest.exists():
            dest.symlink_to(p)
        n = screen[m["query_id"]]
        manifest.append(
            dict(
                query_id=m["query_id"],
                accession=m["accession"],
                local_source_fasta=str(p),
                gtotree_input=str(dest),
                sha256=actual,
                gtdb_taxonomy=m["gtdb_taxonomy"],
                organism=m["organism"],
                assembly_quality_flags=m["flags"],
                highlight=(
                    "SPC0077"
                    if m["query_id"] == "SPC0077"
                    else (
                        "validated_reference_carrier"
                        if m["query_id"] in CARRIERS
                        else ""
                    )
                ),
                nifH=n["nifH_count"],
                nifD=n["nifD_count"],
                nifK=n["nifK_count"],
            )
        )
    write(R / "genome_manifest.tsv", manifest, list(manifest[0]))
    write(
        R / "highlighted_genomes.tsv",
        [m for m in manifest if m["highlight"]],
        list(manifest[0]),
    )
    (R / "fasta_files.txt").write_text(
        "".join(m["gtotree_input"] + "\n" for m in manifest)
    )
    shutil.copy2(OLD / "genome_manifest.tsv", R / "BAC120_source_manifest.tsv")
    shutil.copy2(OLD / "tree/SPC0077_bac120.treefile", R / "BAC120_reference.treefile")
    shutil.copy2(OLD / "marker_QC.tsv", R / "BAC120_marker_QC.tsv")
    assert (
        hashlib.md5((Path(CONFIG_REFERENCE_RESOURCE_1)).read_bytes()).hexdigest()
        == "15624ab137ab177d92a70f8045ccd338"
    )
    versions = {}
    for name, cmd in {
        "GToTree": ["GToTree", "--version"],
        "HMMER": ["hmmsearch", "-h"],
        "Prodigal": ["prodigal", "-v"],
        "MUSCLE": ["muscle", "-version"],
        "trimAl": ["trimal", "--version"],
        "GNU_parallel": ["parallel", "--version"],
        "IQ_TREE": [IQ, "--version"],
        "GToTree_Python": [
            "python",
            "-c",
            "import sys,Bio,pandas,numpy; print(sys.version); print(Bio.__version__,pandas.__version__,numpy.__version__)",
        ],
        "reporting": [
            _hg_sys.executable,
            "-c",
            "import Bio,matplotlib,sys; print(sys.version); print(Bio.__version__,matplotlib.__version__)",
        ],
        "GToTree_commit": ["git", "-C", str(GTT), "rev-parse", "HEAD"],
    }.items():
        p = subprocess.run(cmd, capture_output=True, text=True)
        versions[name] = dict(
            command=cmd, exit_code=p.returncode, output=p.stdout + p.stderr
        )
    (R / "software_versions.json").write_text(json.dumps(versions, indent=2) + "\n")
    (R / "run_configuration.json").write_text(
        json.dumps(
            dict(
                source_BAC120=str(OLD),
                GToTree_source=str(GTT),
                marker_set="Bacteria",
                markers=74,
                hmm_sha256=sha(Path(CONFIG_REFERENCE_RESOURCE_1)),
                hmm_source="https://zenodo.org/records/13858489/files/Bacteria.hmm?download=1",
                genome_downloads=False,
                cpus=cpus,
                genome_hit_fraction_cutoff=0,
                retention_note="-G 0 preserves the exact BAC120 set; GToTree still requires at least one usable marker. Low recovery and counterfactual default <50% filtering are reported explicitly.",
                length_cutoff=0.2,
                best_hit_mode=False,
                validated_carrier_annotation="Four reference genomes designated validated by user; all have prior H/D/K detections. This designation is not independent functional validation by this species-tree workflow.",
            ),
            indent=2,
        )
        + "\n"
    )
    status("GToTree_marker_workflow", genomes=len(rs))
    run(
        [
            "GToTree",
            "-f",
            R / "fasta_files.txt",
            "-H",
            Path(CONFIG_REFERENCE_RESOURCE_1),
            "-o",
            "gtotree",
            "-N",
            "-k",
            "-d",
            "-G",
            "0",
            "-n",
            "1",
            "-j",
            "8",
            "-M",
            "1",
        ],
        "gtotree_console.log",
    )
    alignment = R / "gtotree/Aligned_SCGs.faa"
    assert (
        alignment.is_file() and alignment.stat().st_size > 0
    ), "GToTree did not produce an alignment"
    # Validate set and occupancy with a stdlib parser before inference.
    seqs = {}
    current = None
    for line in alignment.read_text().splitlines():
        if line.startswith(">"):
            current = line[1:].split()[0]
            assert current not in seqs
            seqs[current] = ""
        else:
            seqs[current] += line.strip()
    wanted = {m["query_id"] for m in manifest}
    missing = wanted - set(seqs)
    write(
        R / "excluded_genomes.tsv",
        [
            dict(query_id=g, reason="not_in_GToTree_final_alignment")
            for g in sorted(missing)
        ],
        ["query_id", "reason"],
    )
    assert set(seqs) <= wanted
    assert len(set(map(len, seqs.values()))) == 1
    assert not missing, f"Exact-set requirement: missing genomes {sorted(missing)}"
    assert all(any(c in "ACDEFGHIKLMNPQRSTVWY" for c in s) for s in seqs.values())
    shutil.copy2(alignment, R / "GToTree_Bacteria_alignment.faa")
    status(
        "IQ_TREE_inference",
        genomes=len(seqs),
        alignment_columns=len(next(iter(seqs.values()))),
    )
    run(
        [
            IQ,
            "-s",
            R / "GToTree_Bacteria_alignment.faa",
            "-st",
            "AA",
            "-m",
            "MFP",
            "-B",
            "1000",
            "-alrt",
            "1000",
            "-bnni",
            "-seed",
            "77",
            "-nt",
            "AUTO",
            "-ntmax",
            "8",
            "-pre",
            R / "tree/SPC0077_GToTree_Bacteria",
        ],
        "iqtree_console.log",
    )
    status("reporting")
    run(
        [_hg_sys.executable, Path(__file__).resolve().parent / "06_plot_gtotree.py", "--run-dir", str(R)],
        "reporting.log",
    )
    for m in manifest:
        assert sha(m["local_source_fasta"]) == m["sha256"]
    status("COMPLETE", genomes=len(seqs))
except Exception as e:
    status("FAILED", error=str(e))
    traceback.print_exc()
    sys.exit(1)
