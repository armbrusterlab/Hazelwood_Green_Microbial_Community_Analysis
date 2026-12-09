"""Recover nifHDKE loci in SPC0077 member assemblies with nucleotide alignment and
    compare sequence identity and GC composition, writing member and locus evidence
    tables.

Usage:
    python3 05_recover_member_clusters.py \
        --project-dir /path/to/project_dir \
        --output-dir /path/to/output_dir \
        --membership-table /path/to/membership_table.tsv \
        --hg32-assembly /path/to/hg32_assembly \
        --coassembly-sites-dir /path/to/coassembly_sites_dir

Requirements:
    Biopython, BLAST+ blastn; species-cluster member catalog, member nucleotide FASTAs,
    canonical annotations and nif evidence at the configured paths. Output coordinates
    are 1-based inclusive.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Recover nifHDKE loci in SPC0077 member assemblies with nucleotide alignment and     compare sequence identity and GC composition, writing member and locus evidence     tables.')
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--membership-table", required=True, help='Membership table path.', metavar="PATH")
    parser.add_argument("--hg32-assembly", required=True, help='Hg32 assembly path.', metavar="PATH")
    parser.add_argument("--coassembly-sites-dir", required=True, help='Coassembly sites dir with the original workflow files.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.


# Paths are supplied by this script's command-line arguments.

from pathlib import Path
import csv
import hashlib
import itertools
import json
import shutil
import subprocess
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = _hg_Path(_cli.project_dir)
OUT = _hg_Path(_cli.output_dir)
CAT = _hg_Path(_cli.membership_table)
FAMILIES = {"K02588": "nifH", "K02586": "nifD", "K02591": "nifK", "K02587": "nifE"}


def read(path):
    with open(path) as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write(name, rows):
    rows = list(rows)
    with (OUT / name).open("w") as h:
        w = csv.DictWriter(
            h, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def fasta(path):
    return {r.id: str(r.seq).upper() for r in SeqIO.parse(path, "fasta")}


def savefa(path, rows):
    with Path(path).open("w") as h:
        for name, seq in rows:
            h.write(">" + name + "\n")
            for i in range(0, len(seq), 80):
                h.write(seq[i : i + 80] + "\n")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def stats(seq):
    valid = sum(seq.count(b) for b in "ACGT")
    return dict(
        length_bp=len(seq),
        acgt_bp=valid,
        ambiguous_bp=len(seq) - valid,
        gc_bp=seq.count("G") + seq.count("C"),
        gc_pct=100 * (seq.count("G") + seq.count("C")) / valid if valid else "",
    )


def blast(query, subject, name):
    fields = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qseq sseq"
    args = [
        "blastn",
        "-task",
        "blastn",
        "-query",
        str(query),
        "-subject",
        str(subject),
        "-evalue",
        "1e-10",
        "-dust",
        "no",
        "-outfmt",
        "6 " + fields,
        "-out",
        str(OUT / name),
    ]
    subprocess.run(args, check=True)
    return [
        dict(zip(fields.split(), line.split("\t")))
        for line in (OUT / name).read_text().splitlines()
    ]


def main():
    for d in ["MAGs", "genes", "intervals", "alignments"]:
        (OUT / d).mkdir(exist_ok=True)
    members = [r for r in read(CAT) if r["species_cluster_id"] == "SPC0077"]
    assert len(members) == 3 and all(r["secondary_cluster"] == "225_1" for r in members)
    assert {r["mag_id"] for r in read(CAT) if r["secondary_cluster"] == "225_1"} == {
        r["mag_id"] for r in members
    }
    manifest = [dict(role="membership_catalog", path=str(CAT), sha256=sha(CAT))]
    inventory = []
    genes = []
    composition = []
    mags = {}
    calls = {}
    loci = {}
    for m in members:
        mid = m["mag_id"]
        site = m["source_site"]
        short = mid.split("__", 1)[1]
        src = Path(m["original_fasta"])
        dst = OUT / "MAGs" / (mid + ".fna")
        shutil.copyfile(src, dst)
        seqs = fasta(dst)
        mags[mid] = seqs
        ap = (
            ROOT
            / "site_global_mag_mapping/09_canonical_mag_annotations"
            / site
            / (site + "_canonical")
            / "per_MAG"
            / short
            / "kegg.tsv"
        )
        pp = (
            ROOT
            / "site_global_mag_mapping/08_canonical_mag_proteins"
            / site
            / (site + "_canonical")
            / (short + ".faa")
        )
        prots = {r.id: r for r in SeqIO.parse(pp, "fasta")}
        for role, p in [
            ("member_fasta", src),
            ("canonical_kegg", ap),
            ("canonical_proteins", pp),
        ]:
            manifest.append(dict(role=role, path=str(p), sha256=sha(p)))
        hits = [r for r in read(ap) if r["family"] in FAMILIES]
        calls[mid] = {}
        for hit in hits:
            gene = FAMILIES[hit["family"]]
            pid = hit["original_protein_id"]
            rec = prots[pid]
            parts = rec.description.split(" # ")
            start, end, strand = map(int, parts[1:4])
            attrs = dict(x.split("=", 1) for x in parts[4].split(";") if "=" in x)
            contig = pid.rsplit("_", 1)[0]
            nt = seqs[contig][start - 1 : end]
            if strand == -1:
                nt = str(Seq(nt).reverse_complement())
            translated = str(Seq(nt).translate())
            aa = str(rec.seq)
            # Prodigal normalizes alternative initiators to methionine.
            assert translated[1:] == aa[1:] and translated.count("*") == int(
                translated.endswith("*")
            )
            partial = attrs["partial"]
            status = "complete" if partial == "00" else "partial"
            if status == "complete":
                assert nt[:3] in ["ATG", "GTG", "TTG"] and translated.endswith("*")
            r = dict(
                mag_id=mid,
                gene=gene,
                status=status,
                protein_id=pid,
                contig=contig,
                start=start,
                end=end,
                strand=strand,
                prodigal_partial=partial,
                start_codon=nt[:3],
                terminal_stop=translated.endswith("*"),
                internal_stops=translated[:-1].count("*"),
                **stats(nt),
                nucleotide_sha256=hashlib.sha256(nt.encode()).hexdigest(),
                nucleotide_fasta="genes/" + mid + "__" + gene + ".fna"
            )
            assert (
                gene not in calls[mid]
            ), "Unexpected duplicate needs explicit handling"
            calls[mid][gene] = (r, nt)
            genes.append(r)
            savefa(
                OUT / r["nucleotide_fasta"],
                [
                    (
                        mid
                        + "|"
                        + gene
                        + "|"
                        + status
                        + "|"
                        + contig
                        + ":"
                        + str(start)
                        + "-"
                        + str(end),
                        nt,
                    )
                ],
            )
        assert set(calls[mid]) == set(FAMILIES.values())
        ctgs = {r["contig"] for r, nt in calls[mid].values()}
        assert len(ctgs) == 1
        ctg = ctgs.pop()
        lo = min(r["start"] for r, nt in calls[mid].values())
        hi = max(r["end"] for r, nt in calls[mid].values())
        loci[mid] = (ctg, lo, hi)
        intervals = {
            "recovered_HDKE_interval": seqs[ctg][lo - 1 : hi],
            "locus_contig": seqs[ctg],
            "MAG_excluding_locus_contig": "".join(
                s for c, s in seqs.items() if c != ctg
            ),
            "MAG_excluding_recovered_HDKE_interval": "".join(
                s if c != ctg else s[: lo - 1] + s[hi:] for c, s in seqs.items()
            ),
            "whole_MAG": "".join(seqs.values()),
            "upstream_flank": seqs[ctg][: lo - 1],
            "downstream_flank": seqs[ctg][hi:],
        }
        for region, seq in intervals.items():
            composition.append(
                dict(
                    mag_id=mid,
                    region=region,
                    contig=(
                        ctg
                        if region
                        in [
                            "recovered_HDKE_interval",
                            "locus_contig",
                            "upstream_flank",
                            "downstream_flank",
                        ]
                        else ""
                    ),
                    **stats(seq)
                )
            )
            if region in ["recovered_HDKE_interval", "locus_contig"]:
                savefa(
                    OUT / "intervals" / (mid + "__" + region + ".fna"),
                    [(mid + "|" + region, seq)],
                )
        if site in ["GP1", "GP3"]:
            assembly = (
                _hg_Path(_cli.coassembly_sites_dir)
                / site
                / "01_assembly"
                / (site + "_coassembly.fa")
            )
            kind = "site coassembly"
            samples = sorted(
                p.name.replace(".sorted.bam", "")
                for p in (assembly.parent.parent / "02_mapping").glob("*.sorted.bam")
            )
            name_map = assembly.parent / "contig_name_map.tsv"
            original = next(
                r["OriginalContig"] for r in read(name_map) if r["RenamedContig"] == ctg
            )
            manifest.append(
                dict(
                    role="assembly_contig_name_map",
                    path=str(name_map),
                    sha256=sha(name_map),
                )
            )
        else:
            assembly = (
                _hg_Path(_cli.hg32_assembly)
            )
            kind = "single-sample assembly"
            samples = ["HG32C_S56"]
            original = ctg
        # Stream original assembly to verify exact provenance without loading all contigs.
        original_rec = next(r for r in SeqIO.parse(assembly, "fasta") if r.id == ctg)
        assert str(original_rec.seq).upper() == seqs[ctg]
        inventory.append(
            dict(
                **m,
                retrieved_fasta=str(dst),
                fasta_sha256=sha(dst),
                assembly_type=kind,
                source_assembly=str(assembly),
                source_samples=";".join(samples),
                sample_basis=(
                    "mapping BAM names"
                    if site != "HG32"
                    else "assembly sample identifier"
                ),
                locus_contig=ctg,
                original_assembler_contig=original,
                locus_contig_sha256=hashlib.sha256(seqs[ctg].encode()).hexdigest(),
                recovered_interval_start=lo,
                recovered_interval_end=hi,
                contig_count=len(seqs),
                **stats("".join(seqs.values()))
            )
        )
    ref = next(m["mag_id"] for m in members if m["is_representative"] == "True")
    savefa(
        OUT / "reference_gene_queries.fna",
        [(g, nt) for g, (r, nt) in calls[ref].items()],
    )
    search_summary = []
    for m in members:
        mid = m["mag_id"]
        hs = blast(
            OUT / "reference_gene_queries.fna",
            OUT / "MAGs" / (mid + ".fna"),
            "alignments/" + mid + "__all_MAG_gene_hits.tsv",
        )
        for g in FAMILIES.values():
            gh = [h for h in hs if h["qseqid"] == g]
            best = max(gh, key=lambda h: float(h["bitscore"]))
            assert best["sseqid"] == calls[mid][g][0]["contig"]
            search_summary.append(
                dict(
                    mag_id=mid,
                    gene=g,
                    best_contig=best["sseqid"],
                    query_length=len(calls[ref][g][1]),
                    query_start=int(best["qstart"]),
                    query_end=int(best["qend"]),
                    subject_start=int(best["sstart"]),
                    subject_end=int(best["send"]),
                    percent_identity=float(best["pident"]),
                    aligned_columns=int(best["length"]),
                    additional_contigs_with_hits=";".join(
                        sorted({h["sseqid"] for h in gh} - {best["sseqid"]})
                    ),
                )
            )
    # Gapped nucleotide alignment against the full representative contig. Build
    # position maps, then compare only shared nongap, unambiguous columns.
    refctg, reflo, refhi = loci[ref]
    refseq = mags[ref][refctg]
    maps = {ref: {i: (i, b) for i, b in enumerate(refseq, 1)}}
    alignment_summary = []
    for m in members:
        mid = m["mag_id"]
        if mid == ref:
            continue
        hs = blast(
            OUT / "intervals" / (ref + "__locus_contig.fna"),
            OUT / "intervals" / (mid + "__locus_contig.fna"),
            "alignments/" + mid + "__contig_to_GP3.tsv",
        )
        h = max(hs, key=lambda h: float(h["bitscore"]))
        qpos = int(h["qstart"])
        spos = int(h["sstart"])
        step = 1 if int(h["send"]) >= spos else -1
        posmap = {}
        for qb, sb in zip(h["qseq"], h["sseq"]):
            if qb != "-" and sb != "-":
                posmap[qpos] = (spos, sb.upper())
            if qb != "-":
                qpos += 1
            if sb != "-":
                spos += step
        assert len(posmap) == len(
            mags[mid][loci[mid][0]]
        )  # every member contig base recovered, no insertion
        assert step == 1
        maps[mid] = posmap
        alignment_summary.append(
            dict(
                mag_id=mid,
                reference_mag=ref,
                reference_start=int(h["qstart"]),
                reference_end=int(h["qend"]),
                member_start=int(h["sstart"]),
                member_end=int(h["send"]),
                aligned_columns=int(h["length"]),
                matches=sum(a == b for a, b in zip(h["qseq"], h["sseq"])),
                mismatches=int(h["mismatch"]),
                gap_opens=int(h["gapopen"]),
                percent_identity=float(h["pident"]),
            )
        )
    regions = {
        "shared_locus_contig": (1, len(refseq)),
        "shared_HDKE_interval": (reflo, refhi),
    }
    regions.update({g: (r["start"], r["end"]) for g, (r, nt) in calls[ref].items()})
    common_stats = []
    identities = []
    for region, (lo, hi) in regions.items():
        shared = sorted(
            set.intersection(
                *(
                    set(p for p, (s, b) in mp.items() if lo <= p <= hi and b in "ACGT")
                    for mp in maps.values()
                )
            )
        )
        assert shared
        seqs = {mid: "".join(maps[mid][p][1] for p in shared) for mid in maps}
        savefa(OUT / "alignments" / (region + "__all_member_shared.fna"), seqs.items())
        for mid, seq in seqs.items():
            common_stats.append(
                dict(
                    region=region,
                    mag_id=mid,
                    reference_start=shared[0],
                    reference_end=shared[-1],
                    member_start=maps[mid][shared[0]][0],
                    member_end=maps[mid][shared[-1]][0],
                    **stats(seq)
                )
            )
        for a, b in itertools.combinations(maps, 2):
            matches = sum(x == y for x, y in zip(seqs[a], seqs[b]))
            identities.append(
                dict(
                    comparison="all_three_shared_columns",
                    region=region,
                    mag_a=a,
                    mag_b=b,
                    reference_start=shared[0],
                    reference_end=shared[-1],
                    aligned_acgt_columns=len(shared),
                    matches=matches,
                    mismatches=len(shared) - matches,
                    identity_pct=100 * matches / len(shared),
                )
            )
        # Pair-specific overlap retains full E in GP3 versus HG32.
        for a, b in itertools.combinations(maps, 2):
            ps = sorted(
                p
                for p in set(maps[a]) & set(maps[b])
                if lo <= p <= hi and maps[a][p][1] in "ACGT" and maps[b][p][1] in "ACGT"
            )
            matches = sum(maps[a][p][1] == maps[b][p][1] for p in ps)
            identities.append(
                dict(
                    comparison="pairwise_shared_columns",
                    region=region,
                    mag_a=a,
                    mag_b=b,
                    reference_start=ps[0],
                    reference_end=ps[-1],
                    aligned_acgt_columns=len(ps),
                    matches=matches,
                    mismatches=len(ps) - matches,
                    identity_pct=100 * matches / len(ps),
                )
            )
    write("member_inventory.tsv", inventory)
    write("gene_status_and_GC.tsv", genes)
    write("region_GC.tsv", composition)
    write("whole_MAG_gene_search_summary.tsv", search_summary)
    write("contig_alignment_summary.tsv", alignment_summary)
    write("equivalent_region_GC.tsv", common_stats)
    write("nucleotide_identity.tsv", identities)
    write("input_manifest.tsv", manifest)
    savefa(
        OUT / "all_member_nifHDKE.fna",
        [
            (mid + "|" + g + "|" + r["status"], nt)
            for mid in calls
            for g, (r, nt) in calls[mid].items()
        ],
    )
    summary = dict(
        member_count=len(members),
        gene_count=len(genes),
        complete=sum(r["status"] == "complete" for r in genes),
        partial=sum(r["status"] == "partial" for r in genes),
        not_detected=0,
        reference_mag=ref,
        validation="passed: membership, source contigs, translation, full member-contig alignment coverage",
        blast_version=subprocess.check_output(
            ["blastn", "-version"], text=True
        ).splitlines()[0],
    )
    (OUT / "validation.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
