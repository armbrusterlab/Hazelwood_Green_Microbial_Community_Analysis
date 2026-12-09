"""Expand the SPC0077 genome set with GTDB family representatives, infer a BAC120 tree,
    screen nifHDK and generate comparison/QC outputs.

Usage:
    python3 06_bac120_pipeline.py \
        --output-dir /path/to/output_dir \
        --phylogeny-dir /path/to/phylogeny_dir \
        --project-dir /path/to/project_dir \
        --gtdb-database /path/to/gtdb_database \
        --gtdb-metadata /path/to/gtdb_metadata.tsv \
        --gtdb-bin-dir /path/to/gtdb_bin_dir \
        --hmm-bin-dir /path/to/hmm_bin_dir \
        --previous-run-dir /path/to/previous_run_dir \
        --previous-nif-dir /path/to/previous_nif_dir \
        --gtdb-genomes-dir /path/to/gtdb_genomes_dir

Requirements:
    GTDB-Tk with r226 reference data and bacterial metadata, IQ-TREE, NCBI datasets,
    Prodigal, HMMER, KofamScan/Ruby, rg and GNU parallel; existing genome
    manifests/FASTAs and prior tree/model receipts. Final reporting uses Biopython,
    Matplotlib and Poppler via finalize.py.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Expand the SPC0077 genome set with GTDB family representatives, infer a BAC120 tree,     screen nifHDK and generate comparison/QC outputs.')
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--phylogeny-dir", required=True, help='Phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--gtdb-database", required=True, help='Gtdb database path.', metavar="PATH")
    parser.add_argument("--gtdb-metadata", required=True, help='Gtdb metadata path.', metavar="PATH")
    parser.add_argument("--gtdbtk", default='gtdbtk', help='Gtdbtk path.', metavar="PATH")
    parser.add_argument("--iqtree", default='iqtree2', help='Iqtree path.', metavar="PATH")
    parser.add_argument("--datasets", default='datasets', help='Datasets path.', metavar="PATH")
    parser.add_argument("--gtdb-bin-dir", required=True, help='Gtdb bin dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--hmm-bin-dir", required=True, help='Hmm bin dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--previous-run-dir", required=True, help='Previous run dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--previous-nif-dir", required=True, help='Previous nif dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--gtdb-genomes-dir", required=True, help="GTDB genome FASTA directory for the final source checks.", metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.





CONFIG_PATH_06 = _cli.gtdb_bin_dir + _hg_os.pathsep
CONFIG_PATH_07 = _cli.hmm_bin_dir + _hg_os.pathsep

# Paths are supplied by this script's command-line arguments.

from pathlib import Path
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import traceback
import zipfile
from datetime import datetime, timezone
from collections import Counter

R = _hg_Path(_cli.output_dir)
B = _hg_Path(_cli.phylogeny_dir)
ROOT = _hg_Path(_cli.project_dir)
DB = _hg_Path(_cli.gtdb_database)
META = _hg_Path(_cli.gtdb_metadata)
GT = _cli.gtdbtk
IQ = _cli.iqtree
DS = _cli.datasets
os.environ.update(
    GTDBTK_DATA_PATH=str(DB),
    PYTHONNOUSERSITE="1",
    OMP_NUM_THREADS="8",
    OPENBLAS_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
)
os.environ["PATH"] = CONFIG_PATH_06 + os.environ["PATH"]


def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rs, fields=None):
    with open(p, "w") as f:
        w = csv.DictWriter(
            f, fields or list(rs[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rs)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def status(stage, **kw):
    (R / "status.json").write_text(
        json.dumps(
            dict(stage=stage, utc=datetime.now(timezone.utc).isoformat(), **kw),
            indent=2,
        )
        + "\n"
    )
    print(stage, kw, flush=True)


def run(cmd, name):
    print("RUN", cmd, flush=True)
    with (R / "logs/commands.jsonl").open("a") as f:
        f.write(json.dumps(list(map(str, cmd))) + "\n")
    with (R / "logs" / name).open("w") as f:
        subprocess.run(
            list(map(str, cmd)), stdout=f, stderr=subprocess.STDOUT, check=True
        )


def fasta(p):
    name = None
    seq = []
    with open(p) as f:
        for l in f:
            if l.startswith(">"):
                if name:
                    yield name, "".join(seq).upper()
                name = l[1:].split()[0]
                seq = []
            else:
                seq.append(l.strip())
    if name:
        yield name, "".join(seq).upper()


OLD = _hg_Path(_cli.previous_run_dir)
NIFOLD = _hg_Path(_cli.previous_nif_dir)


def prepare():
    status("preparing")
    fam = [
        x
        for x in rows(R / "inputs/class_representatives.tsv")
        if "f__JACDCH01" in x["gtdb_taxonomy"].split(";")
    ]
    write(R / "inputs/family_representatives.tsv", fam)
    inv = rows(R / "inputs/existing_genomes.tsv")
    old = {x["accession"]: x for x in rows(R / "inputs/previous_genome_manifest.tsv")}
    assert len(inv) == 26 and {x["accession"] for x in inv} == set(old)
    check = dict(
        expected_family_representatives=61,
        observed_family_representatives=len(fam),
        discrepancy=len(fam) - 61,
        existing_genomes=len(inv),
        exact_accession_overlap=len({x["accession"] for x in fam} & set(old)),
    )
    (R / "qc/selection_check.json").write_text(json.dumps(check, indent=2))
    requested = {x["accession"] for x in fam} | set(old)
    md = {}
    selected = []
    with gzip.open(META, "rt") as f:
        for x in csv.DictReader(f, delimiter="\t"):
            aliases = {
                x["accession"].removeprefix("RS_").removeprefix("GB_"),
                x["ncbi_genbank_assembly_accession"],
            } - {"", "none"}
            if aliases & requested:
                selected.append(x)
                for a in aliases:
                    md[a] = x
    write(R / "inputs/gtdb_r226_metadata_subset.tsv", selected)
    localfiles = subprocess.check_output(
        ["rg", "--files", "--hidden", str(ROOT)], text=True
    ).splitlines()
    duplicates = []
    manifest = []
    alias_seen = {}
    for e in inv + [dict(x, source="family_representative") for x in fam]:
        a = e["accession"]
        m = md.get(a, {})
        prev = old.get(a, {})
        aliases = {
            a,
            m.get("accession", "").removeprefix("RS_").removeprefix("GB_"),
            m.get("ncbi_genbank_assembly_accession", ""),
        } - {"", "none"}
        duplicate = next(
            (alias_seen[k] for k in sorted(aliases) if k in alias_seen), None
        )
        if duplicate:
            duplicates.append(
                dict(
                    omitted_accession=a,
                    retained_accession=duplicate,
                    reason=(
                        "exact_accession_overlap"
                        if a == duplicate
                        else "documented_GTDB_r226_GenBank_RefSeq_assembly_pair"
                    ),
                    evidence=m.get("accession", "")
                    + "|"
                    + m.get("ncbi_genbank_assembly_accession", ""),
                )
            )
            continue
        alias_seen.update({k: a for k in aliases})
        comp = prev.get("completeness_pct") or m.get("checkm2_completeness")
        cont = prev.get("contamination_pct") or m.get("checkm2_contamination")
        tax = prev.get("gtdb_taxonomy") or m.get("gtdb_taxonomy", "")
        reason = ""
        flags = []
        if not comp or not cont or comp == "none" or cont == "none":
            reason = "assembly_quality_unavailable"
        elif float(comp) < 50:
            reason = "completeness_below_50pct"
        elif float(cont) > 10:
            reason = "contamination_above_10pct"
        if comp and comp != "none" and float(comp) < 90:
            flags.append("completeness_below_90pct")
        if cont and cont != "none" and float(cont) > 5:
            flags.append("contamination_above_5pct")
        if not tax.startswith("d__Bacteria;"):
            reason = reason or "bacterial_taxonomy_unverified"
        p = Path(e["fasta_path"]) if e.get("fasta_path") else None
        if p and not p.is_file():
            raise RuntimeError("Missing existing FASTA " + str(p))
        if not p:
            found = [
                Path(s)
                for s in localfiles
                if any(k in s for k in aliases)
                and s.endswith((".fna", ".fa", ".fasta", ".fna.gz"))
                and "checkm2_quality" not in s
                and "protein" not in s
                and "nifHDK" not in s
            ]
            if found:
                p = sorted(found, key=lambda x: (x.suffix == ".gz", len(str(x))))[0]
        manifest.append(
            dict(
                accession=a,
                query_id=prev.get("query_id") or "REL_" + a,
                source="existing_26" if a in old else "family_addition",
                organism=prev.get("organism") or m.get("ncbi_organism_name", ""),
                gtdb_taxonomy=tax,
                gtdb_metadata_accession=m.get("accession", ""),
                genbank_alias=m.get("ncbi_genbank_assembly_accession", ""),
                completeness_pct=comp,
                contamination_pct=cont,
                quality_source=prev.get("quality_source") or "GTDB_r226_CheckM2",
                flags=";".join(flags),
                decision="excluded" if reason else "retained",
                exclusion_reason=reason,
                original_fasta_path=str(p.resolve()) if p else "",
                fasta_path="",
                sha256="",
                sequence_sha256="",
                contigs="",
                bp="",
                N50_bp="",
                downloaded=False,
            )
        )
    write(
        R / "duplicate_assemblies.tsv",
        duplicates,
        ["omitted_accession", "retained_accession", "reason", "evidence"],
    )
    write(R / "combined_manifest.tsv", manifest)
    missing = [
        x["accession"]
        for x in manifest
        if not x["original_fasta_path"] and x["decision"] == "retained"
    ]
    (R / "inputs/accessions_to_download.txt").write_text("\n".join(missing) + "\n")
    status(
        "downloading_missing",
        missing=len(missing),
        combined=len(manifest),
        duplicates=len(duplicates),
    )
    if missing:
        run(
            [
                DS,
                "download",
                "genome",
                "accession",
                "--inputfile",
                R / "inputs/accessions_to_download.txt",
                "--include",
                "genome",
                "--filename",
                R / "downloads/missing_genomes.zip",
                "--no-progressbar",
            ],
            "download_missing.log",
        )
        with zipfile.ZipFile(R / "downloads/missing_genomes.zip") as z:
            z.extractall(R / "downloads/ncbi")
    hashes = {}
    for x in manifest:
        if x["decision"] != "retained":
            continue
        a = x["accession"]
        p = Path(x["original_fasta_path"]) if x["original_fasta_path"] else None
        if not p:
            found = list(
                (R / "downloads/ncbi/ncbi_dataset/data" / a).glob("*_genomic.fna")
            )
            assert len(found) == 1, (a, found)
            p = found[0]
            x["downloaded"] = True
        target = R / "genomes" / f"{a}.fna"
        if p.suffix == ".gz":
            with gzip.open(p, "rb") as f, open(target, "wb") as g:
                shutil.copyfileobj(f, g)
        else:
            shutil.copy2(p, target)
        records = list(fasta(target))
        ids = [t[0] for t in records]
        assert records and len(ids) == len(set(ids))
        assert all(s and set(s) <= set("ACGTRYSWKMBDHVN") for _, s in records)
        lengths = sorted([len(s) for _, s in records], reverse=True)
        total = sum(lengths)
        acc = 0
        for l in lengths:
            acc += l
            if acc >= total / 2:
                n50 = l
                break
        digest = hashlib.sha256(
            "\n".join(sorted(s for _, s in records)).encode()
        ).hexdigest()
        x.update(
            original_fasta_path=str(p.resolve()),
            fasta_path=str(target),
            sha256=sha(target),
            sequence_sha256=digest,
            contigs=len(ids),
            bp=total,
            N50_bp=n50,
        )
        if a in old:
            assert x["sha256"] == old[a]["sha256"], a
        if digest in hashes:
            same = hashes[digest]
            x.update(
                decision="excluded",
                exclusion_reason="identical_assembly_sequence_to_" + same,
            )
            duplicates.append(
                dict(
                    omitted_accession=a,
                    retained_accession=same,
                    reason="identical_contig_sequence_multiset",
                    evidence=digest,
                )
            )
        else:
            hashes[digest] = a
    retained = [x for x in manifest if x["decision"] == "retained"]
    write(R / "combined_manifest.tsv", manifest)
    write(R / "genome_manifest.tsv", manifest)
    write(
        R / "duplicate_assemblies.tsv",
        duplicates,
        ["omitted_accession", "retained_accession", "reason", "evidence"],
    )
    write(
        R / "exclusions.tsv",
        [
            dict(
                accession=x["accession"], stage="assembly", reason=x["exclusion_reason"]
            )
            for x in manifest
            if x["decision"] != "retained"
        ],
        ["accession", "stage", "reason"],
    )
    with (R / "inputs/gtdb_batch.tsv").open("w") as f:
        for x in retained:
            f.write(x["fasta_path"] + "\t" + x["query_id"] + "\n")
    (R / "resolved_paths.json").write_text(
        json.dumps(
            dict(
                previous_run=str(OLD),
                metadata=str(META),
                database=str(DB),
                gtdbtk=GT,
                iqtree=IQ,
                datasets=DS,
                previous_nif=str(NIFOLD),
                cpus=8,
            ),
            indent=2,
        )
    )


def main():
    if not (R / "genome_manifest.tsv").is_file():
        prepare()
    retained = [
        x for x in rows(R / "genome_manifest.tsv") if x["decision"] == "retained"
    ]
    for exe, name, args in [
        (GT, "gtdbtk", ["--version"]),
        (IQ, "iqtree", ["--version"]),
        (DS, "datasets", ["--version"]),
        ("hmmalign", "hmmalign", ["-h"]),
        ("prodigal", "prodigal", ["-v"]),
    ]:
        run([exe] + args, name + "_version.txt")
    shutil.copy2(DB / "metadata/metadata.txt", R / "inputs/gtdb_database_metadata.txt")
    status(
        "GTDB_identify", genomes=len(retained), exclusions=rows(R / "exclusions.tsv")
    )
    if not (R / "identify/identify/gtdbtk.bac120.markers_summary.tsv").exists():
        run(
            [
                GT,
                "identify",
                "--batchfile",
                R / "inputs/gtdb_batch.tsv",
                "--out_dir",
                R / "identify",
                "--cpus",
                "8",
            ],
            "identify.log",
        )
    status("GTDB_align")
    if not (R / "align_bac120/align/gtdbtk.bac120.user_msa.fasta.gz").exists():
        run(
            [
                GT,
                "align",
                "--identify_dir",
                R / "identify",
                "--out_dir",
                R / "align_bac120",
                "--skip_gtdb_refs",
                "--min_perc_aa",
                "0",
                "--cpus",
                "8",
            ],
            "align.log",
        )
    seqs = {}
    with gzip.open(R / "align_bac120/align/gtdbtk.bac120.user_msa.fasta.gz", "rt") as f:
        for l in f:
            if l.startswith(">"):
                key = l[1:].strip()
                assert key not in seqs
                seqs[key] = ""
            else:
                seqs[key] += l.strip()
    assert set(seqs) == {x["query_id"] for x in retained}
    assert len({len(s) for s in seqs.values()}) == 1
    L = len(next(iter(seqs.values())))
    markers = {
        x["name"]: x
        for x in rows(R / "identify/identify/gtdbtk.bac120.markers_summary.tsv")
    }
    qc = []
    for x in retained:
        s = seqs[x["query_id"]]
        m = markers[x["query_id"]]
        occ = sum(c in "ACDEFGHIKLMNPQRSTVWY" for c in s) / L
        qc.append(
            dict(
                accession=x["accession"],
                query_id=x["query_id"],
                unique_markers=m["number_unique_genes"],
                multiple_identical_markers=m["number_multiple_genes"],
                multiple_distinct_markers=m["number_multiple_unique_genes"],
                missing_markers=m["number_missing_genes"],
                alignment_columns=L,
                aa_occupancy=occ,
                low_occupancy_flag=occ < 0.5,
                assembly_quality_flags=x["flags"],
            )
        )
    write(R / "marker_QC.tsv", qc)
    with (R / "tree/bac120.faa").open("w") as f:
        for x in retained:
            f.write(">" + x["query_id"] + "\n" + seqs[x["query_id"]] + "\n")
    mask = DB / "masks/gtdb_r226_bac120.mask"
    masktext = mask.read_text().strip()
    assert masktext.count("1") == L
    informative = sum(
        sum(
            v >= 2
            for v in Counter(c for c in col if c in "ACDEFGHIKLMNPQRSTVWY").values()
        )
        >= 2
        for col in zip(*seqs.values())
    )
    validation = dict(
        genomes=len(seqs),
        columns=L,
        parsimony_informative_columns=informative,
        mask=str(mask),
        mask_sha256=sha(mask),
        masked_columns_match_canonical_mask=True,
        marker_set="BAC120 only",
        separate_62_marker_alignment_used=False,
        headers_preserved=True,
        low_occupancy_genomes=[x["accession"] for x in qc if x["low_occupancy_flag"]],
    )
    (R / "qc/alignment_validation.json").write_text(
        json.dumps(validation, indent=2) + "\n"
    )
    status("nif_screening", **validation)
    screen_nif(retained)
    status("IQTREE", **validation)
    run(
        [
            IQ,
            "-s",
            R / "tree/bac120.faa",
            "-st",
            "AA",
            "-m",
            "MFP",
            "-B",
            "1000",
            "-alrt",
            "1000",
            "-bnni",
            "-nt",
            "AUTO",
            "-ntmax",
            "8",
            "-seed",
            "77",
            "-pre",
            R / "tree/SPC0077_bac120",
        ],
        "iqtree_console.log",
    )

    status("inference_complete")
    run(
        [_hg_sys.executable, Path(__file__).resolve().parent / "06_finalize_bac120.py", "--run-dir", str(R), "--gtdb-genomes-dir", _cli.gtdb_genomes_dir],
        "finalize.log",
    )
    status("COMPLETED")


def screen_nif(retained):
    """Reuse the completed accepted screen; annotation production is external."""
    completed = rows(R / "nif_screen/genome_inputs.tsv")
    assert json.loads((R / "nif_screen/run_manifest.json").read_text())["state"] == "COMPLETE"
    assert {x["query_id"]: x["validated_genome_sha256"] for x in completed} == {x["query_id"]: x["sha256"] for x in retained}


if __name__ == "__main__":
    try:
        main()
    except BaseException as e:
        status("FAILED", error=str(e))
        traceback.print_exc()
        sys.exit(1)
