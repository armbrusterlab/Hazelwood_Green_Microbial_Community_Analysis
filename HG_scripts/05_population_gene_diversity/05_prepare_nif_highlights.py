"""Adapt accepted representative nif hits to panel-B gene IDs, verify exact reference
    protein identity, and export overlay and exclusion/provenance tables.

Usage:
    python3 05_prepare_nif_highlights.py \
        --project-dir /path/to/project_dir \
        --population-analysis-dir /path/to/population_analysis_dir \
        --output-dir /path/to/output_dir \
        --gene-diversity-dir /path/to/gene_diversity_dir \
        --readiness-dir /path/to/readiness_dir \
        --gene-evidence /path/to/gene_evidence.tsv \
        --reference-fasta /path/to/reference_fasta

Requirements:
    Biopython; NumPy/Matplotlib through dynamically loaded 05_plot_gene_diversity.py;
    selected-species/panel inputs, accepted nif gene_evidence.tsv, candidate-reference
    gene models, indexed combined FASTA, and saved annotation/diversity tables.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Adapt accepted representative nif hits to panel-B gene IDs, verify exact reference     protein identity, and export overlay and exclusion/provenance tables.')
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--population-analysis-dir", required=True, help='Population analysis dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--gene-diversity-dir", required=True, help='Gene diversity dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--readiness-dir", required=True, help='Saved gene-diversity readiness tables and masks.', metavar="PATH")
    parser.add_argument("--gene-evidence", required=True, help='Gene evidence path.', metavar="PATH")
    parser.add_argument("--reference-fasta", required=True, help='Reference fasta path.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.


# Paths are supplied by this script's command-line arguments.

from pathlib import Path
import csv
import hashlib
import json
import importlib.util
import tempfile
import platform
from collections import defaultdict
from Bio import SeqIO
from Bio.Seq import Seq

ROOT = _hg_Path(_cli.project_dir)
BASE = _hg_Path(_cli.population_analysis_dir)
OUT = _hg_Path(_cli.output_dir)
RUN = _hg_Path(_cli.gene_diversity_dir)
READY = _hg_Path(_cli.readiness_dir)
CAT = _hg_Path(_cli.gene_evidence)
FASTA = _hg_Path(_cli.reference_fasta)


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rs, fields=None):
    with p.open("w", newline="") as f:
        w = csv.DictWriter(
            f, fields or list(rs[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rs)


species = read(BASE / "panel_A_inputs_20261110/species.tsv")
selected = {x["species_id"] for x in species}
ko = {"K02588": "nifH", "K02586": "nifD", "K02591": "nifK"}
catalog = read(CAT)
evidence = [
    x
    for x in catalog
    if x["species_cluster"] in selected
    and x["is_representative"] == "True"
    and x["engine"] == "kofam"
    and x["family"] in ko
]
assert evidence
models = read(READY / "candidate_reference_genes.tsv")
bycontig = defaultdict(list)
for x in models:
    bycontig[x["scaffold"]].append(x)
fai = {}
for line in Path(str(FASTA) + ".fai").read_text().splitlines():
    name, length, offset, bases, width = line.split("\t")[:5]
    fai[name] = tuple(map(int, (length, offset, bases, width)))


def fetch(name):
    length, offset, bases, width = fai[name]
    with FASTA.open("rb") as f:
        f.seek(offset)
        s = (
            f.read(((length + bases - 1) // bases) * width)
            .replace(b"\n", b"")
            .replace(b"\r", b"")[:length]
            .decode()
        )
    assert len(s) == length
    return s


sitecache = {}
hits = []
audit = []
retained = {(x["species_id"], x["gene_id"]) for x in read(OUT / "shared_genes.tsv")}
for e in evidence:
    site, mag = e["mag_id"].split("__", 1)
    if site not in sitecache:
        d = (
            ROOT
            / f"site_global_mag_mapping/09_canonical_mag_annotations/{site}/{site}_canonical"
        )
        mapped = read(d / "protein_id_map.tsv")
        needed = {
            x["protein_id"]
            for x in mapped
            if any(
                x["original_protein_id"] == z["protein_id"]
                and z["mag_id"] == site + "__" + x["MAG"]
                for z in evidence
            )
        }
        proteins = {
            x.id: str(x.seq).upper().removesuffix("*")
            for x in SeqIO.parse(str(d / "combined_proteins.faa"), "fasta")
            if x.id in needed
        }
        sitecache[site] = (mapped, proteins)
    mapped, proteins = sitecache[site]
    matches = [
        x
        for x in mapped
        if x["MAG"] == mag and x["original_protein_id"] == e["protein_id"]
    ]
    assert len(matches) == 1, matches
    source_id = matches[0]["protein_id"]
    protein = proteins[source_id]
    scaffold = e["species_cluster"] + "~" + e["protein_id"].rsplit("_", 1)[0]
    dna = fetch(scaffold)
    matches = []
    for m in bycontig[scaffold]:
        s = dna[int(m["start_1based"]) - 1 : int(m["end_1based"])]
        if m["strand"] == "-":
            s = str(Seq(s).reverse_complement())
        s = s[int(m["phase"]) :]
        p = str(Seq(s[: len(s) // 3 * 3]).translate(table=int(m["translation_table"])))
        partial = m["partial_status"][0 if m["strand"] == "+" else 1] == "1"
        if not partial:
            p = "M" + p[1:]
        if p.removesuffix("*") == protein:
            matches.append(m)
    assert len(matches) == 1, (e, matches)
    m = matches[0]
    key = (e["species_cluster"], m["gene_key"])
    name = ko[e["family"]]
    assert name == e["gene"]
    hits.append(dict(species_id=key[0], gene_id=key[1], nif_gene=name))
    audit.append(
        dict(
            species_id=key[0],
            gene_id=key[1],
            nif_gene=name,
            accepted_KO=e["family"],
            original_protein_id=e["protein_id"],
            canonical_protein_id=source_id,
            representative_MAG=e["mag_id"],
            exact_protein_match=True,
            protein_sha256=hashlib.sha256(protein.encode()).hexdigest(),
            shared_callable=key in retained,
            evidence_source=str(CAT),
        )
    )
assert len({(x["species_id"], x["gene_id"]) for x in hits}) == len(hits)
# Confirm the full-catalog calls cover every corresponding accepted hit in the frozen diversity annotation tables.
for fn in ["gene_functions.tsv", "known_unretained_function_evidence.tsv"]:
    for x in read(RUN / fn):
        if (
            x["species_id"] in selected
            and x["engine"] == "kofam"
            and x["function_id"] in ko
        ):
            assert (x["species_id"], x["gene_key"], ko[x["function_id"]]) in {
                (z["species_id"], z["gene_id"], z["nif_gene"]) for z in hits
            }
write(OUT / "nif_hits.tsv", hits)
write(OUT / "nif_hits_mapping_audit.tsv", audit)
# Keep NCyc-only calls as separate review evidence, without silently treating them as accepted KOfam calls.
accepted = {(e["species_cluster"], e["protein_id"], e["gene"]) for e in evidence}
other = [
    e
    for e in catalog
    if e["species_cluster"] in selected
    and e["is_representative"] == "True"
    and e["engine"] == "ncyc"
    and (e["species_cluster"], e["protein_id"], e["gene"]) not in accepted
]
write(OUT / "ncyc_only_review_candidates.tsv", other, list(catalog[0]))
spec = importlib.util.spec_from_file_location(
    "panel_b", Path(__file__).resolve().parent / "05_plot_gene_diversity.py"
)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
samples = read(BASE / "panel_A_inputs_20261110/samples.tsv")
elig = read(BASE / "panel_A_inputs_20261110/eligibility.tsv")
means, groups, stats = mod.calculate(
    species,
    samples,
    elig,
    read(OUT / "shared_genes.tsv"),
    read(OUT / "gene_pi_long.tsv"),
)
highlights = mod.prepare_highlights(species, means, groups, hits)
with tempfile.TemporaryDirectory(prefix="panel_B_nif_preflight_") as temp:
    mod.draw(species, groups, stats, Path(temp), 7, 4.6, 8, False, highlights)
write(OUT / "nif_highlight_preflight.tsv", highlights)
meta = dict(
    acceptance_rule="Representative-genome accepted KOfam assignments K02588/K02586/K02591 from existing catalog-wide screen; all such hits included irrespective of callable status. NCyc-only family calls saved separately for review.",
    genes=len(hits),
    plotted=sum(x["diversity_status"] == "plotted" for x in highlights),
    without_shared_callable_diversity=sum(
        x["diversity_status"] != "plotted" for x in highlights
    ),
    all_exact_protein_identity=True,
    default_plot_dimensions_pass=True,
    sources=[
        dict(path=str(p), sha256=hashlib.sha256(p.read_bytes()).hexdigest())
        for p in [
            CAT,
            READY / "candidate_reference_genes.tsv",
            RUN / "gene_functions.tsv",
            RUN / "known_unretained_function_evidence.tsv",
        ]
    ],
    limitations="Annotation hits do not establish nitrogen fixation activity, confirmed cluster completeness, or gene absence in other species. NCyc-only calls are not promoted to accepted KOfam calls.",
)
(OUT / "nif_hits_provenance.json").write_text(json.dumps(meta, indent=2) + "\n")
print(json.dumps(meta, indent=2))
print(json.dumps(highlights, indent=2))
assert not (ROOT / "A_manuscript_figures_svg/panel_B_nif_overlay").exists()
