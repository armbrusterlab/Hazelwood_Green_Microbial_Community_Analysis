#!/usr/bin/env python3
"""Resolve exact nucleotide hosts for reviewed nif loci, verify protein translations,
    and stage compatible BAC120 alignments and genome manifests.

Usage:
    python3 06_prepare_hosts.py \
        --output-dir /path/to/output_dir \
        --phylogeny-dir /path/to/phylogeny_dir \
        --project-dir /path/to/project_dir \
        --genome-phylogeny-dir /path/to/genome_phylogeny_dir \
        --bac120-dir /path/to/bac120_dir \
        --broad-tree-dir /path/to/broad_tree_dir \
        --gtdb-database /path/to/gtdb_database \
        --review-dir /path/to/review_dir

Requirements:
    Biopython; reviewed reference/locus tables, local MAG/reference FASTAs, GTDB r226
    database, prior BAC120/GToTree manifests and alignments; NCBI access or cached
    genome/record downloads for missing hosts.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Resolve exact nucleotide hosts for reviewed nif loci, verify protein translations,     and stage compatible BAC120 alignments and genome manifests.')
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--phylogeny-dir", required=True, help='Phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--genome-phylogeny-dir", required=True, help='Genome phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--bac120-dir", required=True, help='Bac120 dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--broad-tree-dir", required=True, help='Broad tree dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--gtdb-database", required=True, help='Gtdb database path.', metavar="PATH")
    parser.add_argument("--review-dir", required=True, help='Review dir with the original workflow files.', metavar="PATH")
    return parser

if __name__ == "__main__":
    _cli = build_parser().parse_args()


import os as _hg_os
import sys as _hg_sys
from pathlib import Path as _hg_Path



# Configuration: original database/reference resources and input/output directories.

# Paths are supplied by this script's command-line arguments.

from pathlib import Path
from collections import defaultdict
from datetime import datetime, timezone
import csv
import json
import gzip
import hashlib
import urllib.request
import urllib.parse
import time
import re
import shutil
from Bio import SeqIO
from Bio.Seq import Seq









GENES = ["nifH", "nifD", "nifK"]




def configure(args):
    """Set paths explicitly before using this module's functions."""
    global _cli, OUT, BASE, ROOT, PHY, OLD, BROAD, DB, REF
    _cli = args
    OUT = _hg_Path(_cli.output_dir)
    BASE = _hg_Path(_cli.phylogeny_dir)
    ROOT = _hg_Path(_cli.project_dir)
    PHY = _hg_Path(_cli.genome_phylogeny_dir)
    OLD = _hg_Path(_cli.bac120_dir)
    BROAD = _hg_Path(_cli.broad_tree_dir)
    DB = _hg_Path(_cli.gtdb_database)
    REF = _hg_Path(_cli.review_dir)
    OUT.mkdir(parents=True, exist_ok=True)
    for name in ["records", "genomes", "alignments", "logs", "trees", "figures", "context"]:
        (OUT / name).mkdir(exist_ok=True)

if __name__ == "__main__":
    configure(_cli)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read(p):
    with Path(p).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rr, fields=None):
    with (OUT / name).open("w") as f:
        w = csv.DictWriter(
            f,
            fields or list(dict.fromkeys(k for r in rr for k in r)),
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        w.writeheader()
        w.writerows(rr)


requests = []


def download(url, p):
    if p.exists():
        requests.append(dict(url=url, path=str(p), status="cached"))
        return True
    for attempt in range(3):
        try:
            with urllib.request.urlopen(
                urllib.request.Request(
                    url, headers={"User-Agent": "matched-bac120-review/1.0"}
                ),
                timeout=100,
            ) as f:
                with Path(str(p) + ".partial").open("wb") as dest:
                    shutil.copyfileobj(f, dest)
            Path(str(p) + ".partial").rename(p)
            requests.append(dict(url=url, path=str(p), status="downloaded"))
            time.sleep(0.4)
            return True
        except Exception as e:
            if attempt == 2:
                requests.append(
                    dict(url=url, path=str(p), status="failed", error=str(e))
                )
                return False
            time.sleep(1 + attempt)


def api(endpoint, params, name):
    p = OUT / "records" / name
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
        + endpoint
        + ".fcgi?"
        + urllib.parse.urlencode(params)
    )
    return json.loads(p.read_text(), strict=False) if download(url, p) else {}


def seqs(path):
    with gzip.open(path, "rt") if str(path).endswith(".gz") else Path(path).open() as f:
        return SeqIO.to_dict(SeqIO.parse(f, "fasta"))


def content_hash(rr):
    h = hashlib.sha256()
    for sid in sorted(rr):
        h.update((sid + "\n" + str(rr[sid].seq).upper() + "\n").encode())
    return h.hexdigest()


def main():
    manifests = read(BASE / "preliminary_nifHDK_dataset/final_tip_manifest.tsv")
    recommend = read(REF / "recommended_preliminary_references.tsv")
    refs = {r["system_id"]: r for r in recommend}
    local = {
        r["genome_id"]: r
        for r in read(BASE / "preliminary_nifHDK_dataset/local_genome_review_rows.tsv")
    }
    prior = {r["accession"]: r for r in read(OLD / "genome_manifest.tsv")}
    sources = [
        BASE / "preliminary_nifHDK_dataset/final_tip_manifest.tsv",
        BASE / "preliminary_nifHDK_trees/trees/HDK.treefile",
        OLD / "genome_manifest.tsv",
        OLD / "qc/alignment_validation.json",
        DB / "masks/gtdb_r226_bac120.mask",
    ]
    sources += list((BASE / "preliminary_nifHDK_dataset").glob("*.faa"))
    sources += list((BROAD / "trees").glob("BAC120_full73*")) + list(
        (BROAD / "alignments").glob("BAC120_full73*")
    )
    protected = {str(p): sha(p) for p in sources if p.is_file()}
    (OUT / "protected_input_hashes.json").write_text(
        json.dumps(protected, indent=2) + "\n"
    )
    mask = (DB / "masks/gtdb_r226_bac120.mask").read_text().strip()
    assert len(mask) == 41084 and mask.count("1") == 5036
    assert json.loads((OLD / "qc/alignment_validation.json").read_text())[
        "mask_sha256"
    ] == sha(DB / "masks/gtdb_r226_bac120.mask")
    hosts = []
    verified = []
    genomecache = {}
    reused = {}
    missing = []
    # Known 73-genome products are read only, and retain their broader context role.
    oldmsa = seqs(OLD / "align_bac120/align/gtdbtk.bac120.user_msa.fasta.gz")
    oldqc = {r["query_id"]: r for r in read(OLD / "marker_QC.tsv")}
    canonical_targets = {}
    for m in manifests:
        tip = m["final_tip_id"]
        isref = m["tip_type"] == "reference"
        gid = m["source_genome_id"]
        h = dict(
            gene_tip_id=tip,
            genome_tip_id="SPC0077" if tip == "SPC0077_associated_nif_locus" else tip,
            comparison_tip_id=tip,
            display_label=(
                m["display_label"]
                if isref
                else (
                    "SPC0077 [genome]" if tip == "SPC0077_associated_nif_locus" else tip
                )
            ),
            source_type=m["tip_type"],
            requested_assembly=gid if isref else "local_MAG:" + gid,
            assembly_accession=(
                gid
                if isref and re.fullmatch(r"GC[AF]_\d+\.\d+", gid)
                else ("UNRESOLVED" if isref else "not_applicable_local_MAG")
            ),
            assembly_mapping_status=(
                "exact_accession_pending_sequence_check"
                if isref
                else "audited_local_representative"
            ),
            source_locus=m["system_id"],
            host_assignment_status=m["host_assignment_status"],
            eligibility_caveats=m["eligibility_caveats"],
            source_primary_HDK_eligible=m["source_primary_HDK_eligible"],
            genome_path="",
            genome_source="",
            BAC120_source="",
            availability="pending",
            missing_reason="",
        )
        path = None
        canon = None
        oldmatch = None
        if not isref:
            path = Path(local[gid]["source_assembly"])
            h["genome_source"] = "audited_local_representative"
            if gid == "SPC0077":
                oldmatch = prior["SPC0077"]
        elif h["assembly_accession"] != "UNRESOLVED":
            acc = h["assembly_accession"]
            oldmatch = prior.get(acc)
            cand = (
                DB
                / "skani/database"
                / acc[:3]
                / acc[4:7]
                / acc[7:10]
                / acc[10:13]
                / (acc + "_genomic.fna.gz")
            )
            if oldmatch:
                path = Path(oldmatch["fasta_path"])
                h["genome_source"] = "existing_73_genome_source"
            elif cand.exists():
                path = cand
                canon = cand
                h["genome_source"] = "exact_accession_GTDB_r226_genome"
            else:
                search = api(
                    "esearch",
                    dict(
                        db="assembly", term=acc + "[Assembly Accession]", retmode="json"
                    ),
                    acc + ".search.json",
                )
                uids = search.get("esearchresult", {}).get("idlist", [])
                summary = (
                    api(
                        "esummary",
                        dict(db="assembly", id=",".join(uids), retmode="json"),
                        acc + ".summary.json",
                    )
                    if uids
                    else {}
                )
                records = summary.get("result", {})
                record = next(
                    (
                        v
                        for v in records.values()
                        if isinstance(v, dict)
                        and (
                            v.get("assemblyaccession") == acc
                            or acc in v.get("synonym", {}).values()
                        )
                    ),
                    None,
                )
                if record:
                    prefix = (
                        record.get("ftppath_refseq")
                        if acc.startswith("GCF_")
                        else record.get("ftppath_genbank")
                    )
                    if prefix:
                        prefix = prefix.replace("ftp://", "https://")
                        stem = prefix.rsplit("/", 1)[1]
                        compressed = OUT / "records" / (acc + ".genomic.fna.gz")
                        if download(
                            prefix + "/" + stem + "_genomic.fna.gz", compressed
                        ):
                            dest = OUT / "genomes" / (acc + ".fna")
                            if not dest.exists():
                                with gzip.open(compressed, "rb") as src, dest.open(
                                    "wb"
                                ) as dst:
                                    shutil.copyfileobj(src, dst)
                            path = dest
                            h["genome_source"] = "NCBI_exact_assembly_download"
                        download(
                            prefix + "/" + stem + "_assembly_report.txt",
                            OUT / "records" / (acc + ".assembly_report.txt"),
                        )
                if path is None:
                    h["missing_reason"] = (
                        "exact_assembly_download_unavailable;no_strain_substitution"
                    )
        else:
            # Exact deposited complete-genome nucleotide is usable without inventing an Assembly accession.
            contig = m["system_id"].split(":")[0]
            for term, tag in [
                (contig, "accession"),
                ("SAMD00749545", "biosample"),
                ("PRJDB17603", "bioproject"),
            ]:
                api(
                    "esearch",
                    dict(db="assembly", term=term, retmode="json"),
                    contig + "." + tag + ".assembly_search.json",
                )
            gp = OUT / "records" / (contig + ".full.gb")
            url = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
                + urllib.parse.urlencode(
                    dict(db="nuccore", id=contig, rettype="gbwithparts", retmode="text")
                )
            )
            if download(url, gp):
                rec = SeqIO.read(gp, "genbank")
                if (
                    rec.id == contig
                    and "complete genome" in rec.description.lower()
                    and len(rec.seq) > 500000
                ):
                    dest = OUT / "genomes" / (contig + ".fna")
                    if not dest.exists():
                        SeqIO.write([rec], dest, "fasta")
                    path = dest
                    h["genome_source"] = "exact_GenBank_complete_genome_record"
                    h["assembly_mapping_status"] = (
                        "assembly_accession_unresolved;exact_complete_genome_AP029618.1_available"
                    )
                    h["nucleotide_source_record"] = contig
                else:
                    h["missing_reason"] = (
                        "unresolved_assembly_and_nucleotide_not_verified_complete_genome"
                    )
        if path is None or not path.exists():
            h["availability"] = "missing"
            hosts.append(h)
            missing.append(h)
            continue
        rr = seqs(path)
        h.update(
            genome_path=str(path),
            genome_file_sha256=sha(path),
            genome_content_sha256=content_hash(rr),
            contigs=len(rr),
            genome_bp=sum(len(r.seq) for r in rr.values()),
        )
        # Verify this genome actually contains all three exact reviewed proteins at the source locus.
        if isref:
            r = refs[m["system_id"]]
            contig = r["contig"]
            candidates = [
                sid
                for sid in rr
                if sid == contig
                or sid.removeprefix("NZ_") == contig.removeprefix("NZ_")
            ]
            report = (
                OUT / "records" / (h["assembly_accession"] + ".assembly_report.txt")
            )
            if (
                not candidates
                and not report.exists()
                and h["assembly_accession"] != "UNRESOLVED"
            ):
                acc = h["assembly_accession"]
                sr = api(
                    "esearch",
                    dict(
                        db="assembly", term=acc + "[Assembly Accession]", retmode="json"
                    ),
                    acc + ".search.json",
                )
                uids = sr.get("esearchresult", {}).get("idlist", [])
                su = (
                    api(
                        "esummary",
                        dict(db="assembly", id=",".join(uids), retmode="json"),
                        acc + ".summary.json",
                    )
                    if uids
                    else {}
                )
                ar = next(
                    (
                        v
                        for v in su.get("result", {}).values()
                        if isinstance(v, dict)
                        and (
                            v.get("assemblyaccession") == acc
                            or acc in v.get("synonym", {}).values()
                        )
                    ),
                    None,
                )
                if ar:
                    ftp = (
                        ar.get("ftppath_refseq")
                        if acc.startswith("GCF_")
                        else ar.get("ftppath_genbank")
                    )
                    if ftp:
                        download(
                            ftp.replace("ftp://", "https://")
                            + "/"
                            + ftp.rsplit("/", 1)[1]
                            + "_assembly_report.txt",
                            report,
                        )
            if not candidates and report.exists():
                for line in report.read_text().splitlines():
                    if line.startswith("#"):
                        continue
                    fields = line.split("\t")
                    if contig in fields:
                        candidates.extend(
                            sid for sid in [fields[4], fields[6]] if sid in rr
                        )
            candidates = list(dict.fromkeys(candidates))
            allgood = len(candidates) == 1
            for gene in GENES:
                expected = str(
                    next(
                        s.seq
                        for s in SeqIO.parse(
                            REF / ("recommended_" + gene + ".faa"), "fasta"
                        )
                        if s.id == f'R{int(r["selection_order"]):02}_{gene}'
                    )
                )
                # Coordinates come from the verified original local system, not independent top-hit ranks.
                ls = [
                    x
                    for x in read(REF / "candidate_locus_associations.tsv")
                    if x["gene"] == gene
                    and x["sequence_sha256"] == m[gene + "_sequence_sha256"]
                    and x["contig"] == contig
                ]
                matches = []
                for l in ls:
                    if len(candidates) != 1:
                        continue
                    dna = rr[candidates[0]].seq[int(l["start"]) - 1 : int(l["end"])]
                    if str(l["strand"]) == "-1":
                        dna = dna.reverse_complement()
                    if len(dna) % 3:
                        continue
                    protein = str(dna.translate(table=11))
                    protein = protein[:-1] if protein.endswith("*") else protein
                    # Complete alternative bacterial starts are translated as initiator M; no sequence is repaired.
                    if (
                        protein
                        and expected.startswith("M")
                        and str(dna[:3]).upper()
                        in ["ATG", "GTG", "TTG", "CTG", "ATT", "ATC", "ATA"]
                    ):
                        protein = "M" + protein[1:]
                    if protein == expected:
                        matches.append(l)
                good = bool(matches)
                allgood &= good
                verified.append(
                    dict(
                        gene_tip_id=tip,
                        assembly=h["assembly_accession"],
                        contig=contig,
                        genome_contig=candidates[0] if len(candidates) == 1 else "",
                        gene=gene,
                        exact_reviewed_translation=good,
                        expected_sequence_sha256=m[gene + "_sequence_sha256"],
                        coordinate_evidence=";".join(
                            f'{l["start"]}-{l["end"]}:{l["strand"]}' for l in matches
                        ),
                        genome_path=str(path),
                    )
                )
            if not allgood:
                h["availability"] = "missing"
                h["missing_reason"] = (
                    "specified_assembly_does_not_verify_all_exact_locus_translations;no_substitution"
                )
                hosts.append(h)
                missing.append(h)
                continue
            if h["assembly_accession"] != "UNRESOLVED":
                h["assembly_mapping_status"] = (
                    "exact_assembly_and_all_HDK_translations_verified"
                )
        h["availability"] = "available_exact_source"
        if oldmatch and oldmatch["query_id"] in oldmsa:
            oldrr = seqs(Path(oldmatch["fasta_path"]))
            if content_hash(oldrr) == h["genome_content_sha256"]:
                s = str(oldmsa[oldmatch["query_id"]].seq)
                assert len(s) == 5036
                reused[h["genome_tip_id"]] = s
                h["BAC120_source"] = "reused_73_genome_alignment"
                h["BAC120_source_tip"] = oldmatch["query_id"]
                h["BAC120_marker_QC_json"] = json.dumps(
                    oldqc.get(oldmatch["query_id"], {})
                )
        elif canon:
            canonical_targets[("RS_" if gid.startswith("GCF_") else "GB_") + gid] = h
        hosts.append(h)
        write("host_mapping.tsv", hosts)
        print(
            tip, h["availability"], h["genome_source"], h["BAC120_source"], flush=True
        )
    # Extract exact-accession canonical masked MSA rows. Same release and mask are required.
    if canonical_targets:
        current = None
        parts = []

        def store(sid, pp):
            if sid in canonical_targets:
                host = canonical_targets[sid]
                s = "".join(pp).upper()
                if len(s) == len(mask):
                    s = "".join(c for c, keep in zip(s, mask) if keep == "1")
                assert len(s) == 5036, (sid, len(s))
                reused[host["genome_tip_id"]] = s
                host["BAC120_source"] = (
                    "GTDB_r226_exact_accession_reference_MSA_canonical_mask"
                )
                host["BAC120_source_tip"] = sid

        with (DB / "msa/gtdb_r226_bac120.faa").open() as f:
            for line in f:
                if line.startswith(">"):
                    store(current, parts)
                    current = line[1:].split()[0]
                    parts = []
                elif current in canonical_targets:
                    parts.append(line.strip())
            store(current, parts)
    with (OUT / "alignments/reused_BAC120.faa").open("w") as f:
        for tip, s in reused.items():
            f.write(">" + tip + "\n" + s + "\n")
    missing_markers = [
        h
        for h in hosts
        if h["availability"] == "available_exact_source"
        and h["genome_tip_id"] not in reused
    ]
    with (OUT / "gtdb_batch.tsv").open("w") as f:
        for h in missing_markers:
            f.write(h["genome_path"] + "\t" + h["genome_tip_id"] + "\t11\n")
    write("host_mapping.tsv", hosts)
    write("locus_genome_verification.tsv", verified)
    write("missing_hosts.tsv", missing, list(hosts[0]))
    write("network_requests.tsv", requests, ["url", "path", "status", "error"])
    # Record context paths, not a replacement/re-inference of the 73-host tree.
    context = dict(
        tree=str(BROAD / "trees/BAC120_full73.treefile"),
        labelled_tree=str(BROAD / "trees/BAC120_full73_accession_taxonomy.nwk"),
        figure=str(BROAD / "figures/BAC120_full73.svg"),
        alignment=str(BROAD / "alignments/BAC120_full73_clean.faa"),
        role="preserved_73_genome_broader_context;not_used_as_the_matched_tree",
    )
    (OUT / "context/broader_73_genome_context.json").write_text(
        json.dumps(context, indent=2) + "\n"
    )
    (OUT / "preparation_summary.json").write_text(
        json.dumps(
            dict(
                requested_hosts=len(hosts),
                available_exact_hosts=sum(
                    h["availability"] == "available_exact_source" for h in hosts
                ),
                unresolved_assembly_accessions=[
                    h["gene_tip_id"]
                    for h in hosts
                    if h["assembly_accession"] == "UNRESOLVED"
                ],
                missing_hosts=len(missing),
                reused_BAC120_rows=len(reused),
                fresh_marker_extractions=len(missing_markers),
                GTDB_release="r226",
                canonical_columns=5036,
                mask_sha256=sha(DB / "masks/gtdb_r226_bac120.mask"),
            ),
            indent=2,
        )
        + "\n"
    )
    print((OUT / "preparation_summary.json").read_text(), flush=True)


if __name__ == "__main__":
    main()
