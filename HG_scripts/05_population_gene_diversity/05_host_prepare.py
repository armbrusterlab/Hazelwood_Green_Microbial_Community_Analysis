"""Prepare SPC0077 host-audit references, compare member ANI without nif contigs, and
    competitively map paired reads against exact-deduplicated reference sequences.

Usage:
    python3 05_host_prepare.py \
        --project-dir /path/to/project_dir \
        --output-dir /path/to/output_dir \
        --reliability-dir /path/to/reliability_dir \
        --member-dir /path/to/member_dir \
        --coassembly-fasta /path/to/coassembly_fasta

Requirements:
    Biopython, configured minimap2/skani/SAMtools; member_inventory.tsv and FASTAs,
    prior competitive/member-locus references, full GP3 coassembly FASTA and saved
    competitive paired FASTQs. Also imported for paths/I/O by the coverage and evidence
    summaries.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Prepare SPC0077 host-audit references, compare member ANI without nif contigs, and     competitively map paired reads against exact-deduplicated reference sequences.')
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--reliability-dir", required=True, help='Reliability dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--member-dir", required=True, help='Member dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--minimap2", default='minimap2', help='Minimap2 path.', metavar="PATH")
    parser.add_argument("--skani", default='skani', help='Skani path.', metavar="PATH")
    parser.add_argument("--samtools", default='samtools', help='Samtools path.', metavar="PATH")
    parser.add_argument("--coassembly-fasta", required=True, help='Coassembly fasta path.', metavar="PATH")
    return parser

if __name__ == "__main__":
    _cli = build_parser().parse_args()


import os as _hg_os
import sys as _hg_sys
from pathlib import Path as _hg_Path



# Configuration: original database/reference resources and input/output directories.





# Paths are supplied by this script's command-line arguments.

import os
import csv
import json
import hashlib
import subprocess
import time
from pathlib import Path
from Bio import SeqIO








os.environ.update(OMP_NUM_THREADS="4", OPENBLAS_NUM_THREADS="1")



def configure(args):
    """Set paths explicitly before using this module's functions."""
    global _cli, R, O, P, M, MM, SK, SAM
    _cli = args
    R = _hg_Path(_cli.project_dir)
    O = _hg_Path(_cli.output_dir)
    P = _hg_Path(_cli.reliability_dir)
    M = _hg_Path(_cli.member_dir)
    MM = _cli.minimap2
    SK = _cli.skani
    SAM = _cli.samtools

if __name__ == "__main__":
    configure(_cli)


def read(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rs):
    rs = list(rs)
    with open(O / p, "w") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rs[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rs)


def run(a, name):
    with open(O / (name + ".stdout"), "w") as f, open(O / (name + ".stderr"), "w") as e:
        t = time.time()
        s = subprocess.run(list(map(str, a)), stdout=f, stderr=e)
    (O / (name + ".command.json")).write_text(
        json.dumps(
            dict(
                args=list(map(str, a)), returncode=s.returncode, seconds=time.time() - t
            ),
            indent=2,
        )
    )
    if s.returncode:
        raise RuntimeError(name)


if __name__ == "__main__":
    members = read(M / "member_inventory.tsv")
    for m in members:
        fn = O / (m["source_site"] + "_without_nif_contig.fna")
        with fn.open("w") as f:
            SeqIO.write(
                (
                    r
                    for r in SeqIO.parse(m["original_fasta"], "fasta")
                    if r.id != m["locus_contig"]
                ),
                f,
                "fasta",
            )
    for site in ["GP1", "HG32"]:
        run(
            [
                SK,
                "dist",
                "-r",
                O / "GP3_without_nif_contig.fna",
                "-q",
                O / (site + "_without_nif_contig.fna"),
                "-t",
                "2",
            ],
            "ANI_without_nif_" + site,
        )
    # Preserve canonical IDs from prior exact-deduplicated competitive reference.
    # Add EVERY GP3 assembly sequence and the other same-species nif contigs.
    paths = [
        (P / "competitive/competitive.fna", "prior_competitive", ""),
        (
            _hg_Path(_cli.coassembly_fasta),
            "full_GP3_assembly",
            "GP3_FULL~",
        ),
        (P / "host/member_locus_contigs.fna", "independent_nif_contigs", "MEMBER~"),
    ]
    seen = {}
    aliases = []
    ref = O / "full_assembly_competitive.fna"
    if not ref.exists():
        with ref.open("w") as f:
            for path, source, prefix in paths:
                for r in SeqIO.parse(path, "fasta"):
                    seq = str(r.seq).upper()
                    d = hashlib.sha256(seq.encode()).hexdigest()
                    name = prefix + r.id
                    if d not in seen:
                        seen[d] = name
                        f.write(">" + name + "\n" + seq + "\n")
                    aliases.append(
                        dict(
                            canonical=seen[d],
                            alias=name,
                            source=source,
                            sha256=d,
                            length=len(seq),
                        )
                    )
        write("competitive_sequence_aliases.tsv", aliases)
        (O / "reference_build.json").write_text(
            json.dumps(
                dict(
                    inputs=[str(p) for p, _, _ in paths],
                    unique_sequences=len(seen),
                    aliases=len(aliases),
                    policy="Full nucleotide exact duplicates collapsed; reverse-complement and partial matches retained as competitors. Prior equivalence classes must also be consulted.",
                ),
                indent=2,
            )
        )
    index = O / "full_assembly_competitive.mmi"
    if not index.exists():
        run(
            [MM, "-x", "sr", "-I", "8G", "-t", "4", "-d", index, ref],
            "competitive_index",
        )
    sam = O / "competitive.sam"
    if not sam.exists():
        run(
            [
                MM,
                "-a",
                "-x",
                "sr",
                "--MD",
                "--secondary=yes",
                "-N",
                "30",
                "-p",
                "0.5",
                "-t",
                "4",
                index,
                P / "competitive/all_R1.fq",
                P / "competitive/all_R2.fq",
            ],
            "competitive_mapping",
        )
        (O / "competitive_mapping.stdout").rename(sam)
    if not (O / "competitive.sorted.bam").exists():
        run(
            [SAM, "sort", "-@", "1", "-o", O / "competitive.sorted.bam", sam],
            "competitive_sort",
        )
        run([SAM, "index", O / "competitive.sorted.bam"], "competitive_bam_index")
    print("PREPARE_COMPLETE", flush=True)
