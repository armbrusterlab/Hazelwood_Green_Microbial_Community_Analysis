"""Audit the expanded BAC120/nif screen, compare supported topology with the previous
    tree, and export labeled trees, multipage figures and provenance summaries.

Usage:
    python3 06_finalize_bac120.py \
        --run-dir /path/to/run_dir \
        --gtdb-genomes-dir /path/to/gtdb_genomes_dir

Requirements:
    Biopython, Matplotlib, GNU parallel, Poppler pdfinfo/pdftotext; configured GTDB r226
    reference FASTAs, family/genome manifests, marker QC, prior/new alignments and
    trees, IQ-TREE logs and nif-screen receipts.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Audit the expanded BAC120/nif screen, compare supported topology with the previous     tree, and export labeled trees, multipage figures and provenance summaries.')
    parser.add_argument("--run-dir", required=True, help='Existing run directory: reads saved inputs/results and writes summaries here.', metavar="PATH")
    parser.add_argument("--gtdb-genomes-dir", required=True, help='Gtdb genomes dir with the original workflow files.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.

CONFIG_PATH_02 = _cli.gtdb_genomes_dir
# Paths are supplied by this script's command-line arguments.

from pathlib import Path
import csv
import copy
import gzip
import hashlib
import json
import math
import re
import platform
import subprocess
from collections import Counter, defaultdict
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from Bio import Phylo

R = _hg_Path(_cli.run_dir)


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


def support(c):
    return c.name or (f"{c.confidence:g}" if c.confidence is not None else "")


import Bio

(R / "logs/reporting_versions.json").write_text(
    json.dumps(
        dict(
            python=platform.python_version(),
            biopython=Bio.__version__,
            matplotlib=matplotlib.__version__,
        ),
        indent=2,
    )
)
with (R / "logs/gnu_parallel_version.txt").open("w") as f:
    subprocess.run(
        ["parallel", "--version"], stdout=f, stderr=subprocess.STDOUT, check=True
    )
family_rows = rows(R / "inputs/family_representatives.tsv")
meta_rows = rows(R / "inputs/gtdb_r226_metadata_subset.tsv")
meta_aliases = {}
for m in meta_rows:
    for a in [
        m["accession"].removeprefix("GB_").removeprefix("RS_"),
        m["ncbi_genbank_assembly_accession"],
    ]:
        meta_aliases[a] = m
family_audit = []
for f in family_rows:
    m = meta_aliases.get(f["accession"], {})
    family_audit.append(
        dict(
            accession=f["accession"],
            exact_family_in_input="f__JACDCH01" in f["gtdb_taxonomy"].split(";"),
            gtdb_r226_record=m.get("accession", ""),
            r226_representative=m.get("gtdb_representative", ""),
            same_taxonomy=m.get("gtdb_taxonomy") == f["gtdb_taxonomy"],
            exact_family_in_r226="f__JACDCH01" in m.get("gtdb_taxonomy", "").split(";"),
        )
    )
write(R / "qc/family_selection_validation.tsv", family_audit)
selection = json.loads((R / "qc/selection_check.json").read_text())
selection.update(
    unique_selected_accessions=len({f["accession"] for f in family_rows}),
    r226_representatives=sum(x["r226_representative"] == "t" for x in family_audit),
    taxonomy_discrepancies=sum(not x["same_taxonomy"] for x in family_audit),
)
(R / "qc/selection_check.json").write_text(json.dumps(selection, indent=2) + "\n")
allrows = rows(R / "genome_manifest.tsv")
rs = [x for x in allrows if x["decision"] == "retained"]
byid = {x["query_id"]: x for x in rs}


# Independently check staged assemblies against the exact frozen GTDB genome data.
def seqhash(p):
    seqs = []
    seq = []
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt") as f:
        for l in f:
            if l.startswith(">"):
                if seq:
                    seqs.append("".join(seq).upper())
                seq = []
            else:
                seq.append(l.strip())
    if seq:
        seqs.append("".join(seq).upper())
    return hashlib.sha256("\n".join(sorted(seqs)).encode()).hexdigest()


sourcechecks = []
for m in rs:
    a = m["gtdb_metadata_accession"].removeprefix("RS_").removeprefix("GB_")
    p = None
    if a.startswith(("GCA_", "GCF_")):
        prefix, digits = a.split("_")
        digits = digits.split(".")[0]
        p = (
            Path(CONFIG_PATH_02)
            / prefix
            / digits[:3]
            / digits[3:6]
            / digits[6:9]
            / (a + "_genomic.fna.gz")
        )
    available = bool(p and p.is_file())
    equiv = seqhash(p) == m["sequence_sha256"] if available else None
    sourcechecks.append(
        dict(
            accession=m["accession"],
            gtdb_accession=a,
            source_path=m["original_fasta_path"],
            source_file_sha256=sha(m["original_fasta_path"]),
            canonical_gtdb_path=str(p or ""),
            canonical_genome_available=available,
            contig_sequence_multiset_identical=equiv,
            comparison_method="case_normalized_contig_multiset_excluding_headers",
            assembly_pair_verified=equiv if a != m["accession"] else "same_accession",
        )
    )
    # A mismatch is reported explicitly; GTDB metadata may describe a different paired sequence representation.
    if available and not equiv:
        raise RuntimeError(
            "Genome differs from frozen GTDB assembly: " + m["accession"]
        )
write(R / "qc/assembly_source_validation.tsv", sourcechecks)
verified_aliases = [
    dict(
        accession=x["accession"],
        equivalent_accession=x["gtdb_accession"],
        evidence="GTDB_r226_documented_pair_and_identical_contig_sequence_multiset",
        canonical_path=x["canonical_gtdb_path"],
    )
    for x in sourcechecks
    if x["assembly_pair_verified"] is True
]
write(
    R / "verified_assembly_aliases.tsv",
    verified_aliases,
    ["accession", "equivalent_accession", "evidence", "canonical_path"],
)
for m, x in zip(rs, sourcechecks):
    m["assembly_level"] = meta_aliases.get(m["accession"], {}).get(
        "ncbi_assembly_level",
        "local_MAG" if m["accession"] == "SPC0077" else "unavailable",
    )
    m.update(
        original_source_file_sha256=x["source_file_sha256"],
        canonical_gtdb_sequence_identical=x["contig_sequence_multiset_identical"],
        verified_equivalent_accession=(
            x["gtdb_accession"] if x["assembly_pair_verified"] is True else ""
        ),
        canonical_validation_path=x["canonical_gtdb_path"],
    )
write(R / "combined_manifest.tsv", allrows)
write(R / "genome_manifest.tsv", allrows)
qc = rows(R / "marker_QC.tsv")
tables = dict(
    l.split("\t")
    for l in (R / "identify/identify/gtdbtk.translation_table_summary.tsv")
    .read_text()
    .splitlines()
    if l.strip()
)
for x in qc:
    assert (
        sum(
            int(x[k])
            for k in [
                "unique_markers",
                "multiple_identical_markers",
                "multiple_distinct_markers",
                "missing_markers",
            ]
        )
        == 120
    )
    x.update(
        markers_recovered=120 - int(x["missing_markers"]),
        marker_recovery_pct=100 * (120 - int(x["missing_markers"])) / 120,
        translation_table=tables[x["query_id"]],
        decision="retained",
        reason=(
            "flagged_low_occupancy_retained_for_consistency_with_previous_workflow"
            if x["low_occupancy_flag"] == "True"
            else "passes_assembly_screen_and_has_usable_BAC120_alignment"
        ),
    )
write(R / "marker_QC.tsv", qc)
qby = {x["query_id"]: x for x in qc}
receipt_path = R / "nif_screen/run_manifest.json"
receipt = json.loads(receipt_path.read_text())
assert receipt["state"] == "COMPLETE"
receipt.update(
    manifest=str(R / "inputs/nif_manifest.tsv"),
    manifest_sha256=sha(R / "inputs/nif_manifest.tsv"),
    scanner_sha256=sha(R / "scripts/scan_nifDHK.py"),
    aggregate_manifest_scope="all_retained_genomes",
)
receipt_path.write_text(json.dumps(receipt, indent=2) + "\n")
(R / "nif_screen/input_manifest.tsv").write_bytes(
    (R / "inputs/nif_manifest.tsv").read_bytes()
)
rawdirs = {
    p.name: str(p)
    for p in (R / "nif_batches").glob("batch_*/*")
    if p.is_dir() and (p / "run.log").is_file()
}
nif = rows(R / "nif_screen/nifHDK_summary.tsv")
hits = rows(R / "nif_screen/nifHDK_hits.tsv")
hby = defaultdict(list)
for h in hits:
    hby[h["genome_id"]].append(h)
for x in nif:
    m = byid[x["genome_id"]]
    hs = hby[x["genome_id"]]
    x.update(
        accession=m["accession"],
        source=m["source"],
        gtdb_taxonomy=m["gtdb_taxonomy"],
        completeness_pct=m["completeness_pct"],
        contamination_pct=m["contamination_pct"],
        assembly_flags=m["flags"],
        genome_sha256=m["sha256"],
        screen_execution="complete",
        assembly_level=m["assembly_level"],
        raw_output_directory=rawdirs[x["genome_id"]],
        below_threshold_candidate_hits=sum(h["passes_threshold"] == "0" for h in hs),
        interpretation=(
            "three_model_KOfam_candidates_not_functionally_validated"
            if x["screen_status"] == "all_three_detected"
            else (
                "partial_gene_set_detected"
                if x["screen_status"] == "partial_set_detected"
                else "not_detected_at_fixed_model_thresholds"
            )
        ),
        uncertainty="Nif_Vnf_Anf_and_related_paralogs_not_resolved;activity_not_established"
        + (
            ";estimated_completeness_below_90pct_limits_nondetection"
            if float(m["completeness_pct"]) < 90
            else ""
        )
        + (
            ";draft_or_MAG_assembly_limits_nondetection"
            if m["assembly_level"].lower() not in {"complete genome", "complete_genome"}
            else ""
        )
        + (
            ";below_threshold_candidates_present"
            if any(h["passes_threshold"] == "0" for h in hs)
            else ""
        ),
    )
write(R / "nif_screening.tsv", nif)
write(
    R / "new_genomes_nif_screening.tsv",
    [x for x in nif if x["source"] == "family_addition"],
)
write(
    R / "nif_accepted_hits.tsv",
    [h for h in hits if h["passes_threshold"] == "1"],
    (
        list(hits[0])
        if hits
        else [
            "genome_id",
            "protein_id",
            "gene",
            "KO",
            "threshold",
            "score",
            "evalue",
            "passes_threshold",
            "score_type",
        ]
    ),
)
nby = {x["genome_id"]: x for x in nif}


def alignment(p):
    result = {}
    key = None
    with gzip.open(p, "rt") as f:
        for l in f:
            if l.startswith(">"):
                key = l[1:].strip()
                result[key] = ""
            else:
                result[key] += l.strip()
    return result


olda = alignment(
    R.parent
    / "run_04_candidates_20261110/align_bac120/align/gtdbtk.bac120.user_msa.fasta.gz"
)
newa = alignment(R / "align_bac120/align/gtdbtk.bac120.user_msa.fasta.gz")
alnchecks = [
    dict(
        query_id=k,
        previous_columns=len(v),
        expanded_columns=len(newa[k]),
        same_sequence=v == newa[k],
        changed_columns=sum(a != b for a, b in zip(v, newa[k])),
    )
    for k, v in olda.items()
]
write(R / "qc/previous_26_alignment_comparison.tsv", alnchecks)
oldn = rows(
    R.parent.parent
    / "nifDHK_kofam/run_03_tree26_20261110/all26_screen/nifHDK_summary.tsv"
)
newn = {x["genome_id"]: x for x in nif}
for x in oldn:
    y = newn[x["genome_id"]]
    assert all(
        x[k] == y[k]
        for k in [
            "nifH_count",
            "nifD_count",
            "nifK_count",
            "screen_status",
            "three_distinct_proteins_support",
            "translation_table",
        ]
    ), x["genome_id"]

new = Phylo.read(R / "tree/SPC0077_bac120.treefile", "newick")
old = Phylo.read(R / "inputs/previous_tree.treefile", "newick")
new.rooted = False
old.rooted = False
assert {t.name for t in new.get_terminals()} == set(byid)
oldids = {t.name for t in old.get_terminals()}
assert oldids <= set(byid)


# Unrooted bipartitions are invariant to the arbitrary Newick serialization junction.
def edges(t):
    allids = {c.name for c in t.get_terminals()}
    for c in t.find_clades():
        if c is t.root:
            continue
        side = {x.name for x in c.get_terminals()}
        yield side, allids - side, c


def focal(t):
    tips = {c.name: c for c in t.get_terminals()}
    f = tips["SPC0077"]
    near = sorted((t.distance(f, c), a) for a, c in tips.items() if a != "SPC0077")
    sides = []
    for a, b, c in edges(t):
        s = a if "SPC0077" in a else b
        if len(a) > 1 and len(b) > 1:
            sides.append((len(s), sorted(s - {"SPC0077"}), support(c), c.branch_length))
    sides.sort(key=lambda x: (x[0], x[1]))
    small = sides[0]
    return dict(
        nearest_patristic_genome=near[0][1],
        nearest_patristic_distance=near[0][0],
        smallest_focal_split_other_tips=small[1],
        smallest_focal_split_support_SHaLRT_UFBoot=small[2],
        smallest_focal_split_branch_length=small[3],
        terminal_cherry_sister=small[1][0] if len(small[1]) == 1 else None,
    )


prev = focal(old)
curr = focal(new)


def splits(t, universe):
    result = set()
    for a, b, c in edges(t):
        a = a & universe
        b = b & universe
        if len(a) > 1 and len(b) > 1:
            x, y = tuple(sorted(a)), tuple(sorted(b))
            result.add(min(x, y))
    return result


osplits = splits(old, oldids)
nsplits = splits(new, oldids)


def annotated_split(t, rank):
    tips = {c.name for c in t.get_terminals()}
    members = {gid for gid in tips if rank in byid[gid]["gtdb_taxonomy"].split(";")}
    exact = []
    for a, b, c in edges(t):
        if a == members or b == members:
            exact.append(support(c))
    return dict(
        annotation=rank,
        members=len(members),
        forms_unrooted_split=bool(exact),
        support_SHaLRT_UFBoot=exact,
    )


comparison = dict(
    previous=prev,
    expanded=curr,
    shared_tips=len(oldids),
    previous_nontrivial_splits=len(osplits),
    expanded_induced_nontrivial_splits=len(nsplits),
    shared_nontrivial_splits=len(osplits & nsplits),
    unweighted_RF_distance=len(osplits ^ nsplits),
    previous_only_splits=[list(s) for s in sorted(osplits - nsplits)],
    expanded_only_splits=[list(s) for s in sorted(nsplits - osplits)],
    unrooted=True,
    outgroup=None,
    previous_family_split=annotated_split(old, "f__JACDCH01"),
    expanded_family_split=annotated_split(new, "f__JACDCH01"),
    previous_genus_split=annotated_split(old, "g__ZC4RG19"),
    expanded_genus_split=annotated_split(new, "g__ZC4RG19"),
)
(R / "comparison.json").write_text(json.dumps(comparison, indent=2) + "\n")

console = (R / "logs/iqtree_console.log").read_text()
report = (R / "tree/SPC0077_bac120.iqtree").read_text()
model = re.search(r"Best-fit model according to BIC:\s*(.+)", report)
composition = []
for l in console.splitlines():
    m = re.match(r"\s*\d+\s+(\S+)\s+([\d.]+)%\s+(passed|failed)\s+([\d.]+)%", l)
    if m and m.group(1) in byid:
        composition.append(
            dict(
                accession=byid[m.group(1)]["accession"],
                query_id=m.group(1),
                gaps_ambiguity_pct=m.group(2),
                composition_chi2_test=m.group(3),
                p_value_pct=m.group(4),
            )
        )
assert len(composition) == len(rs), (
    "Missing IQ-TREE composition results",
    len(composition),
    len(rs),
)
write(
    R / "qc/iqtree_composition.tsv",
    composition,
    [
        "accession",
        "query_id",
        "gaps_ambiguity_pct",
        "composition_chi2_test",
        "p_value_pct",
    ],
)
(R / "qc/inference_warnings.txt").write_text(
    "\n".join(
        l
        for l in console.splitlines()
        if "WARNING" in l or "sequences failed composition" in l
    )
    + "\n"
)

# All branch supports are rendered. Graphical orientation is not an evolutionary root.
labels = {}
for gid, m in byid.items():
    n = nby[gid]
    q = qby[gid]
    tax = {
        v.split("__", 1)[0]: v.split("__", 1)[1]
        for v in m["gtdb_taxonomy"].split(";")
        if "__" in v
    }
    labels[gid] = (
        f"{m['accession']} | {tax.get('g','')} | {tax.get('f','')} | nif {n['nifH_count']}/{n['nifD_count']}/{n['nifK_count']} | BAC {q['markers_recovered']}/120"
        + (" *" if m["flags"] or q["low_occupancy_flag"] == "True" else "")
    )
colors = {
    gid: (
        "#b91c1c"
        if gid == "SPC0077"
        else "#1d4ed8" if m["source"] == "family_addition" else "#263238"
    )
    for gid, m in byid.items()
}
n = len(rs)
with PdfPages(R / "SPC0077_BAC120_annotated.pdf") as pdf:
    for lengths in [True, False]:
        t = copy.deepcopy(new)
        if not lengths:
            for c in t.find_clades():
                c.branch_length = 1.0 if c is not t.root else 0.0
        fig, ax = plt.subplots(figsize=(30, max(18, n * 0.36)))
        Phylo.draw(
            t,
            axes=ax,
            do_show=False,
            label_func=lambda c: labels.get(c.name, ""),
            branch_labels=lambda c: support(c) if not c.is_terminal() else None,
            label_colors=colors,
        )
        for txt in ax.texts:
            txt.set_fontsize(8.5 if " | " in txt.get_text() else 7)
            if "SPC0077" in txt.get_text():
                txt.set_weight("bold")
                txt.set_color("#b91c1c")
        depth = max(t.depths().values())
        ax.set_xlim(-depth * 0.02, depth * 2.55)
        ax.set_yticks([])
        ax.set_ylabel("")
        ax.set_xlabel(
            "Amino-acid substitutions/site"
            if lengths
            else "Cladogram: branch lengths not shown"
        )
        if not lengths:
            ax.set_xticks([])
        ax.set_title(
            f"SPC0077 expanded family BAC120 species tree: {n} genomes\nUnrooted topology; arbitrary display junction, no outgroup. Internal support: SH-aLRT / UFBoot.\nRed: SPC0077; blue: family additions; black: existing references. nif H/D/K counts are KOfam candidates. * Assembly/marker QC flag.",
            fontsize=15,
        )
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)
    # Text appendix maps accessions to complete taxonomy and screening caveats at readable size.
    for start in range(0, n, 28):
        fig, ax = plt.subplots(figsize=(25, 15))
        ax.axis("off")
        ax.set_title(
            "Genome annotations: full GTDB r226 taxonomy and quality\nNondetection is threshold-specific; incomplete MAGs can miss genes. KOfam candidates do not establish nitrogen fixation.",
            fontsize=13,
        )
        lines = []
        for m in rs[start : start + 28]:
            lines.append(
                f"{m['accession']} | {m['organism']} | completeness {m['completeness_pct']}%; contamination {m['contamination_pct']}%\n{m['gtdb_taxonomy']}"
            )
        ax.text(0, 0.98, "\n\n".join(lines), va="top", fontsize=8.5, family="monospace")
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)
raw = R / "tree/SPC0077_bac120.treefile"
(R / "SPC0077_BAC120_unrooted.nwk").write_bytes(raw.read_bytes())
labeled = copy.deepcopy(new)
for tip in labeled.get_terminals():
    tip.name = labels[tip.name]
Phylo.write(
    labeled, R / "SPC0077_BAC120_labeled.nwk", "newick", format_branch_length="%1.10f"
)
check = Phylo.read(R / "SPC0077_BAC120_labeled.nwk", "newick")
assert Counter(support(c) for c in check.get_nonterminals()) == Counter(
    support(c) for c in new.get_nonterminals()
)
for m in rs:
    assert sha(m["fasta_path"]) == m["sha256"]
val = json.loads((R / "qc/alignment_validation.json").read_text())
sel = json.loads((R / "qc/selection_check.json").read_text())
ex = rows(R / "exclusions.tsv")
old_sis = prev["terminal_cherry_sister"]
new_sis = curr["terminal_cherry_sister"]
interpretation = (
    "SPC0077 retains the same terminal-cherry sister genome."
    if old_sis and old_sis == new_sis
    else (
        "The added family representatives change the terminal-cherry sister relationship."
        if old_sis != new_sis
        else "Neither topology provides a unique terminal-cherry sister; use the focal split and nearest-tip results."
    )
)
new_nif_counts = Counter(
    x["screen_status"] for x in nif if x["source"] == "family_addition"
)
summary = f"""# SPC0077 family expansion comparison

Selected {sel['observed_family_representatives']} representatives by exact taxonomy rank f__JACDCH01 (expected 61; discrepancy {sel['discrepancy']}; confirmed r226 representatives {sel['r226_representatives']}; taxonomy discrepancies {sel['taxonomy_discrepancies']}). The 26-genome inventory was retained, including SPC0077 and Frankia. Exact accession overlap: {sel['exact_accession_overlap']}. Final retained genomes: {len(rs)}; new family genomes: {sum(m['source']=='family_addition' for m in rs)}; assembly exclusions: {len(ex)}. See duplicate_assemblies.tsv for deduplication evidence. Eight GCA/GCF aliases were sequence-verified (verified_assembly_aliases.tsv); no additional GCA/GCF candidate occurrences needed collapse. Available frozen GTDB assemblies matched the staged sequences in {sum(x['contig_sequence_multiset_identical'] is True for x in sourcechecks)} cases, with no mismatches; other source paths and hashes remain explicit.

Previous SPC0077 terminal-cherry sister: {old_sis or 'no unique terminal-cherry sister'}; focal split support SH-aLRT/UFBoot: {prev['smallest_focal_split_support_SHaLRT_UFBoot']}.
Expanded terminal-cherry sister: {new_sis or 'no unique terminal-cherry sister'}; focal split support SH-aLRT/UFBoot: {curr['smallest_focal_split_support_SHaLRT_UFBoot']}.
Previous closest tip by patristic distance: {prev['nearest_patristic_genome']} ({prev['nearest_patristic_distance']:.6g}). Expanded closest tip: {curr['nearest_patristic_genome']} ({curr['nearest_patristic_distance']:.6g}). A nearest tip is not necessarily a sister in an unrooted tree.

{interpretation} The expanded GTDB-annotated family f__JACDCH01 ({comparison['expanded_family_split']['members']} tips) forms an unrooted split: {comparison['expanded_family_split']['forms_unrooted_split']}, support {comparison['expanded_family_split']['support_SHaLRT_UFBoot']}. The annotated genus ZC4RG19 forms an unrooted split: {comparison['expanded_genus_split']['forms_unrooted_split']}, support {comparison['expanded_genus_split']['support_SHaLRT_UFBoot']}. Among the shared 26 tips, the expanded induced tree retains {len(osplits&nsplits)}/{len(osplits)} previous nontrivial splits; unweighted Robinson-Foulds distance is {len(osplits^nsplits)}. Detailed focal splits and changed shared-tip bipartitions are in comparison.json. The reidentified masked sequences for the original 26 genomes are identical to the previous alignment: {all(x['same_sequence'] for x in alnchecks)}. This compares inferred trees rather than testing topological alternatives. Family assignments are GTDB metadata annotations, not a fresh taxonomic classification. Neither serialization junction nor Frankia is treated as an evolutionary root.

BAC120 alignment: {val['columns']} canonical r226 masked columns, {val['parsimony_informative_columns']} parsimony-informative sites. Selected BIC model: {model.group(1).strip() if model else 'see IQ-TREE report'}. Inference used ModelFinder, 1,000 UFBoot, 1,000 SH-aLRT, seed 77, and at most 8 CPUs. All supports, including weak values, are retained. Composition failures: {sum(x['composition_chi2_test']=='failed' for x in composition)}; low-AA-occupancy genomes: {len(val['low_occupancy_genomes'])}. These and incomplete MAGs limit interpretation.

All retained genomes were screened consistently using frozen KOfam profiles and thresholds from the previous 26-genome analysis. Existing 26-genome counts were reproduced exactly. Among the new family genomes, {new_nif_counts.get('none_detected',0)} had no threshold-passing nifH/D/K hit, {new_nif_counts.get('partial_set_detected',0)} had a partial set, and {new_nif_counts.get('all_three_detected',0)} had all three. SPC0077 retains {nby['SPC0077']['nifH_count']}/{nby['SPC0077']['nifD_count']}/{nby['SPC0077']['nifK_count']} passing H/D/K candidates on three distinct proteins. Sampling more threshold-negative family genomes does not establish gene absence, ancestral state, gene gain/loss or transfer. nif_screening.tsv separates complete screen execution, threshold-specific nondetection, partial sets, below-threshold candidates and incomplete-assembly uncertainty. Three-model candidates do not resolve Nif/Vnf/Anf or other paralogs or prove activity. No nifHDK gene tree was built; the separate 62-marker analysis was not used.
"""
(R / "COMPARISON.md").write_text(summary)
methods = """# Reproducible methods

All work is isolated in this new run directory. inputs/ snapshots the family selector, previous 26-genome manifest/tree and annotation model receipts. Selection matches the exact semicolon-delimited GTDB family rank. Existing local FASTAs are preferred, and downloads include only unresolved retained accessions. Documented GTDB r226 GenBank/RefSeq aliases and exact contig-sequence multisets are checked; accession digit similarity or shared strain names alone are not equivalence evidence. combined_manifest.tsv resolves paths and includes hashes and quality decisions. duplicate_assemblies.tsv records omitted candidate occurrences and evidence. exclusions.tsv records assembly exclusions explicitly.

Assembly eligibility follows the existing workflow: bacterial taxonomy, completeness >=50%, contamination <=10%, with completeness <90% and contamination >5% flagged. Existing hash-matched assembly quality estimates are reused; additions use exact GTDB r226 metadata CheckM2 estimates. CheckM2 is not rerun. Contig count, size, N50, nucleotide alphabet and unique FASTA IDs are checked. Every retained genome undergoes GTDB-Tk identify and align with r226 BAC120 profiles, --skip_gtdb_refs and --min_perc_aa 0. Low occupancy is flagged and retained, matching the previous workflow, rather than silently filtered. Canonical mask hash and length, 120-marker accounting, alignment dimensions and taxon sets are verified. The separate 62-marker data are never read.

IQ-TREE commands and versions are under logs/, with -st AA -m MFP -B 1000 -alrt 1000 -bnni -nt AUTO -ntmax 8 -seed 77. Tree topology is unrooted; there is no established biological outgroup. Branch support order is SH-aLRT/UFBoot. PDF phylogram and cladogram use the arbitrary Newick junction for display only. Raw Newick preserves the original output. Comparison uses unrooted bipartitions and induced splits on shared tips, an adjacent terminal cherry when present, and patristic nearest tips as a separate measure.

The frozen previous KOfam profiles and matching KO list are copied and hashes checked. The verified prior scan_nifDHK.py is reused unchanged. Prodigal -p meta uses GTDB-detected genetic codes. KOfamScan --threshold-scale 1 uses nifH K02588 full-score 366.07, nifD K02586 full-score 550.53 and nifK K02591 domain-score 427.47. Calls count distinct passing proteins; support for all three requires three distinct proteins. Raw candidates, below-threshold scores, proteins, GFFs, commands and model hashes are retained. Eight independent genome batches run the unchanged scanner with KOfam --cpu 1 per batch and a shared eight-CPU affinity; outputs are merged only after every batch reports COMPLETE. The interrupted serial attempt is preserved separately and contributes no final calls. Every retained assembly is rerun, allowing exact validation against prior calls on the original 26 genomes. Unsuccessful execution cannot become a nondetection call. Incomplete assemblies and three-model functional ambiguity are explicitly flagged. No nitrogenase gene tree is inferred.
"""
(R / "METHODS.md").write_text(methods)
(R / "qc/final_validation.json").write_text(
    json.dumps(
        dict(
            genomes=len(rs),
            existing_26_retained=True,
            existing_26_nif_calls_reproduced=True,
            all_genome_hashes_match=True,
            previous_26_alignments_identical=all(x["same_sequence"] for x in alnchecks),
            internal_support_labels_preserved=True,
            unrooted=True,
            model=model.group(1).strip() if model else None,
        ),
        indent=2,
    )
)
pdf_commands = [
    ["pdfinfo", str(R / "SPC0077_BAC120_annotated.pdf")],
    ["pdftotext", str(R / "SPC0077_BAC120_annotated.pdf"), "-"],
]
with (R / "logs/commands.jsonl").open("a") as f:
    for cmd in pdf_commands:
        f.write(json.dumps(cmd) + "\n")
pdfinfo = subprocess.check_output(pdf_commands[0], text=True)
pdftext = subprocess.check_output(pdf_commands[1], text=True)
(R / "qc/pdfinfo.txt").write_text(pdfinfo)
expected_pages = 2 + math.ceil(len(rs) / 28)
assert int(re.search(r"^Pages:\s*(\d+)", pdfinfo, re.M).group(1)) == expected_pages
assert all(m["accession"] in pdftext for m in rs), "PDF is missing genome labels"
for name in [
    "combined_manifest.tsv",
    "duplicate_assemblies.tsv",
    "marker_QC.tsv",
    "nif_screening.tsv",
    "SPC0077_BAC120_unrooted.nwk",
    "SPC0077_BAC120_annotated.pdf",
    "COMPARISON.md",
]:
    assert (R / name).is_file() and (R / name).stat().st_size > 0, name
receipt_path = R / "qc/final_validation.json"
receipt = json.loads(receipt_path.read_text())
receipt.update(
    pdf_pages=expected_pages,
    pdf_all_accessions_present=True,
    all_requested_deliverables_present=True,
)
receipt_path.write_text(json.dumps(receipt, indent=2))
(R / "README.md").write_text(
    """# SPC0077 family-expanded BAC120 analysis

- [Concise placement comparison](COMPARISON.md)
- [Combined resolved genome manifest](combined_manifest.tsv)
- [Duplicate assemblies and evidence](duplicate_assemblies.tsv)
- [Verified GCA/GCF assembly aliases](verified_assembly_aliases.tsv)
- [Assembly exclusions and reasons](exclusions.tsv)
- [BAC120 marker QC](marker_QC.tsv)
- [nif screening with uncertainty and raw-output paths](nif_screening.tsv)
- [Newly added genomes: nif screening](new_genomes_nif_screening.tsv)
- [Unrooted Newick tree](SPC0077_BAC120_unrooted.nwk)
- [Readable annotated PDF](SPC0077_BAC120_annotated.pdf)
- [Methods](METHODS.md)
- [Detailed unrooted topology comparison](comparison.json)
- [Artifact checksums](SHA256SUMS)

All previous work remains in its original directories. Raw genome FASTAs, GTDB marker outputs, masked alignment, IQ-TREE reports and bootstrap files, frozen KOfam models, predicted proteins, GFFs, annotation candidates, versions, commands and logs are retained here. The incomplete initial serial screen is marked interrupted and contributes no final calls. The completed independent batches are in nif_batches/; nif_screen/ contains merged, validated calls. QC receipts are in qc/. No outgroup or nifHDK gene tree was used, and the separate 62-marker analysis is outside this workflow.
"""
)
with (R / "SHA256SUMS").open("w") as f:
    for p in sorted(R.rglob("*")):
        if (
            p.is_file()
            and p.name
            not in ["SHA256SUMS", "pipeline.log", "status.json", "finalize.log"]
            and "__pycache__" not in str(p)
        ):
            f.write(sha(p) + "  " + str(p.relative_to(R)) + "\n")
print(summary, flush=True)
