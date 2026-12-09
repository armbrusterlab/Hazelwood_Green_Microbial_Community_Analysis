"""Audit GToTree marker retention/alignment and compare its unrooted tree with BAC120,
    exporting annotated trees, figures and topology diagnostics.

Usage:
    python3 06_plot_gtotree.py \
        --run-dir /path/to/run_dir

Requirements:
    Biopython, Matplotlib; configured genome manifest, GToTree alignment/marker
    counts/partitions and temporary marker list, BAC120 reference tree, IQ-TREE
    tree/report/logs and nif-screen evidence.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Audit GToTree marker retention/alignment and compare its unrooted tree with BAC120,     exporting annotated trees, figures and topology diagnostics.')
    parser.add_argument("--run-dir", required=True, help='Existing run directory: reads saved inputs/results and writes summaries here.', metavar="PATH")
    parser.add_argument("--qc-only", action="store_true", help="Write alignment and marker QC, then stop before plotting.")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.

# Paths are supplied by this script's command-line arguments.

from pathlib import Path
import copy
import csv
import hashlib
import json
import math
import re
import shutil
import sys
from collections import Counter
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from Bio import Phylo

R = _hg_Path(_cli.run_dir)
AA = set("ACDEFGHIKLMNPQRSTVWY")


def rows(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rs, fields):
    with open(p, "w") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rs)


def fasta(p):
    d = {}
    g = None
    for l in p.read_text().splitlines():
        if l.startswith(">"):
            g = l[1:].split()[0]
            assert g not in d
            d[g] = ""
        else:
            d[g] += l.strip()
    return d


def sup(c):
    return c.name or (f"{c.confidence:g}" if c.confidence is not None else "")


def edges(t):
    u = {x.name for x in t.get_terminals()}
    for c in t.find_clades():
        if c is t.root:
            continue
        a = {x.name for x in c.get_terminals()}
        yield a, u - a, c


def focal(t):
    tips = {x.name: x for x in t.get_terminals()}
    near = sorted(
        (t.distance(tips["SPC0077"], v), k) for k, v in tips.items() if k != "SPC0077"
    )
    sides = []
    for a, b, c in edges(t):
        if min(len(a), len(b)) <= 1:
            continue
        s = a if "SPC0077" in a else b
        sides.append((len(s), sorted(s - {"SPC0077"}), sup(c), c.branch_length))
    sides.sort(key=lambda x: (x[0], x[1]))
    s = sides[0]
    return dict(
        terminal_cherry_sister=s[1][0] if len(s[1]) == 1 else None,
        smallest_focal_split_other_tips=s[1],
        smallest_focal_split_support_SHaLRT_UFBoot=s[2],
        smallest_focal_split_branch_length=s[3],
        nearest_patristic_genome=near[0][1],
        nearest_patristic_distance=near[0][0],
    )


def splits(t):
    d = {}
    for a, b, c in edges(t):
        if min(len(a), len(b)) > 1:
            key = min(tuple(sorted(a)), tuple(sorted(b)))
            d[key] = sup(c)
    return d


def exact_split(t, group):
    hits = [sup(c) for a, b, c in edges(t) if a == group or b == group]
    return dict(
        tips=sorted(group), forms_unrooted_split=bool(hits), support_SHaLRT_UFBoot=hits
    )


manifest = rows(R / "genome_manifest.tsv")
byid = {m["query_id"]: m for m in manifest}
wanted = set(byid)
seqs = fasta(R / "GToTree_Bacteria_alignment.faa")
assert set(seqs) == wanted
raw = rows(R / "gtotree/SCG_hit_counts.tsv")
rawby = {r["assembly_id"]: r for r in raw}
assert set(rawby) == wanted
markers = list(raw[0])[1:]
assert len(markers) == 74
summary = {r["assembly_id"]: r for r in rows(R / "gtotree/Genomes_summary_info.tsv")}
parts = []
for line in (R / "gtotree/run_files/Partitions.txt").read_text().splitlines():
    m = re.match(r"AA,\s*(\S+)\s*=\s*(\d+)-(\d+)", line)
    assert m, line
    parts.append((m[1], int(m[2]) - 1, int(m[3])))
marker_columns = sum(e - s for _, s, e in parts)
length = len(next(iter(seqs.values())))
updated_lists = list((R / "gtotree").glob("gtotree.tmp.*/updated_genes_list.tmp"))
assert len(updated_lists) == 1, updated_lists
default_cutoff_target_count = len(updated_lists[0].read_text().splitlines())
default_cutoff = math.floor(0.5 * default_cutoff_target_count + 0.5)
assert len({len(x) for x in seqs.values()}) == 1
assert length - marker_columns == 5 * (len(parts) - 1)
for seq in seqs.values():
    for (_, _, a), (_, b, _) in zip(parts, parts[1:]):
        assert seq[a:b] == "XXXXX"
qcs = []
for m in manifest:
    g = m["query_id"]
    v = [int(rawby[g][k]) for k in markers]
    s = summary[g]
    blocks = [seqs[g][a:b] for _, a, b in parts]
    occ = sum(c in AA for block in blocks for c in block) / marker_columns
    qc = dict(
        query_id=g,
        accession=m["accession"],
        target_markers=74,
        markers_detected=sum(x > 0 for x in v),
        single_copy_markers=sum(x == 1 for x in v),
        multicopy_markers=sum(x > 1 for x in v),
        missing_markers=sum(x == 0 for x in v),
        markers_after_length_filter=int(s["num_SCG_hits_after_len_filt"]),
        markers_with_canonical_AAs_after_trimming=sum(
            any(c in AA for c in block) for block in blocks
        ),
        marker_alignment_columns=marker_columns,
        alignment_columns_with_X_spacers=length,
        canonical_AA_occupancy_excluding_spacers=occ,
        low_occupancy_below_50pct=occ < 0.5,
        below_default_50pct_marker_count=int(s["num_SCG_hits_after_len_filt"])
        < default_cutoff,
        GToTree_in_final_alignment=s["in_final_tree"],
        assembly_quality_flags=m["assembly_quality_flags"],
        highlight=m["highlight"],
    )
    qcs.append(qc)
write(R / "marker_QC.tsv", qcs, list(qcs[0]))
qby = {q["query_id"]: q for q in qcs}
permarker = []
partby = {k: (a, b) for k, a, b in parts}
for k in markers:
    counts = [int(rawby[g][k]) for g in wanted]
    bounds = partby.get(k)
    present = (
        sum(any(c in AA for c in seqs[g][bounds[0] : bounds[1]]) for g in wanted)
        if bounds
        else 0
    )
    permarker.append(
        dict(
            marker=k,
            genomes_with_any_hit=sum(x > 0 for x in counts),
            genomes_single_copy=sum(x == 1 for x in counts),
            genomes_multicopy=sum(x > 1 for x in counts),
            genomes_missing=sum(x == 0 for x in counts),
            retained_in_concatenation=bounds is not None,
            trimmed_alignment_columns=bounds[1] - bounds[0] if bounds else 0,
            genomes_with_canonical_AAs_after_trimming=present,
        )
    )
write(R / "marker_by_marker_QC.tsv", permarker, list(permarker[0]))
shutil.copy2(R / "gtotree/SCG_hit_counts.tsv", R / "marker_hit_counts.tsv")
shutil.copy2(R / "gtotree/Genomes_summary_info.tsv", R / "GToTree_genome_summary.tsv")
shutil.copy2(R / "gtotree/run_files/Partitions.txt", R / "GToTree_partitions.txt")
qc_summary = dict(
    input_genomes=73,
    retained_genomes=len(seqs),
    excluded_genomes=sorted(wanted - set(seqs)),
    target_markers=74,
    default_genome_filter_target_count=default_cutoff_target_count,
    default_genome_minimum_marker_count=default_cutoff,
    retained_markers=len(parts),
    trimmed_marker_columns=marker_columns,
    alignment_columns_including_X_spacers=length,
    spacer_columns=length - marker_columns,
    detected_marker_range=[
        min(q["markers_detected"] for q in qcs),
        max(q["markers_detected"] for q in qcs),
    ],
    post_length_filter_marker_range=[
        min(q["markers_after_length_filter"] for q in qcs),
        max(q["markers_after_length_filter"] for q in qcs),
    ],
    low_occupancy_genomes=[
        q["query_id"] for q in qcs if q["low_occupancy_below_50pct"]
    ],
    below_default_marker_filter=[
        q["query_id"] for q in qcs if q["below_default_50pct_marker_count"]
    ],
    highlighted_genomes=[q for q in qcs if q["highlight"]],
)
(R / "marker_QC_summary.json").write_text(json.dumps(qc_summary, indent=2) + "\n")
if _cli.qc_only:
    print(json.dumps(qc_summary, indent=2))
    sys.exit(0)
new = Phylo.read(R / "tree/SPC0077_GToTree_Bacteria.treefile", "newick")
old = Phylo.read(R / "BAC120_reference.treefile", "newick")
assert (
    {x.name for x in new.get_terminals()}
    == wanted
    == {x.name for x in old.get_terminals()}
)
oldsp, newsp = splits(old), splits(new)
family = {g for g, m in byid.items() if "f__JACDCH01" in m["gtdb_taxonomy"].split(";")}
genus = {
    g
    for g, m in byid.items()
    if any(
        t.startswith("g__ZC4RG19") and t == "g__ZC4RG19"
        for t in m["gtdb_taxonomy"].split(";")
    )
}
comparison = dict(
    BAC120=focal(old),
    GToTree_Bacteria=focal(new),
    tips=len(wanted),
    shared_nontrivial_splits=len(set(oldsp) & set(newsp)),
    BAC120_nontrivial_splits=len(oldsp),
    GToTree_nontrivial_splits=len(newsp),
    unweighted_RF_distance=len(set(oldsp) ^ set(newsp)),
    BAC120_family_split=exact_split(old, family),
    GToTree_family_split=exact_split(new, family),
    BAC120_ZC4RG19_split=exact_split(old, genus),
    GToTree_ZC4RG19_split=exact_split(new, genus),
    unrooted=True,
    outgroup=None,
)
comparison["same_terminal_cherry_sister"] = (
    comparison["BAC120"]["terminal_cherry_sister"] is not None
    and comparison["BAC120"]["terminal_cherry_sister"]
    == comparison["GToTree_Bacteria"]["terminal_cherry_sister"]
)
comparison["highlighted_reference_distances"] = []
for g, m in byid.items():
    if m["highlight"] == "validated_reference_carrier":
        comparison["highlighted_reference_distances"].append(
            dict(
                query_id=g,
                BAC120_distance_from_SPC0077=old.distance("SPC0077", g),
                GToTree_distance_from_SPC0077=new.distance("SPC0077", g),
            )
        )
(R / "comparison.json").write_text(json.dumps(comparison, indent=2) + "\n")
splitrows = []
for key in sorted(set(oldsp) | set(newsp)):
    splitrows.append(
        dict(
            canonical_split_side=";".join(key),
            BAC120_present=key in oldsp,
            GToTree_present=key in newsp,
            BAC120_support_SHaLRT_UFBoot=oldsp.get(key, ""),
            GToTree_support_SHaLRT_UFBoot=newsp.get(key, ""),
        )
    )
write(R / "split_comparison.tsv", splitrows, list(splitrows[0]))
report = (R / "tree/SPC0077_GToTree_Bacteria.iqtree").read_text()
model = re.search(r"Best-fit model according to BIC:\s*(.+)", report)
console = (R / "logs/iqtree_console.log").read_text()
warnings = [
    l
    for l in console.splitlines()
    if "WARNING" in l or "sequences failed composition" in l
]
(R / "inference_warnings.txt").write_text("\n".join(warnings) + "\n")
composition = []
for l in console.splitlines():
    m = re.match(r"\s*\d+\s+(\S+)\s+([\d.]+)%\s+(passed|failed)\s+([\d.]+)%", l)
    if m and m[1] in wanted:
        composition.append(
            dict(
                query_id=m[1],
                gaps_ambiguity_pct=m[2],
                chi2_composition=m[3],
                p_value_pct=m[4],
            )
        )
assert len(composition) == 73, len(composition)
write(R / "IQTREE_composition_QC.tsv", composition, list(composition[0]))
selected_model = model[1].strip() if model else "See IQ-TREE report"
shutil.copy2(
    R / "tree/SPC0077_GToTree_Bacteria.treefile", R / "SPC0077_GToTree_Bacteria.nwk"
)
labels = {}
colors = {}
for g, m in byid.items():
    tax = {
        x.split("__", 1)[0]: x.split("__", 1)[1]
        for x in m["gtdb_taxonomy"].split(";")
        if "__" in x
    }
    tag = (
        " | SPC0077"
        if g == "SPC0077"
        else " | validated carrier" if m["highlight"] else ""
    )
    labels[g] = (
        f"{m['accession']} | {tax.get('g','')} | {tax.get('f','')} | {qby[g]['markers_after_length_filter']}/74"
        + tag
        + (
            " *"
            if qby[g]["low_occupancy_below_50pct"] or m["assembly_quality_flags"]
            else ""
        )
    )
    colors[g] = (
        "#b91c1c" if g == "SPC0077" else "#1d4ed8" if m["highlight"] else "#263238"
    )
labeled = copy.deepcopy(new)
for tip in labeled.get_terminals():
    tip.name = labels[tip.name]
Phylo.write(labeled, R / "SPC0077_GToTree_Bacteria_labeled.nwk", "newick")
oldf, newf = comparison["BAC120"], comparison["GToTree_Bacteria"]
lines = [
    f"Exact input set: 73 local BAC120 genomes; excluded genomes: {len(wanted-set(seqs))}.",
    f"Bacteria HMMs: 74 targets; retained markers: {len(parts)}; trimmed marker columns: {marker_columns:,}.",
    f"Final GToTree alignment: {length:,} columns, including {length-marker_columns} standard X separator columns.",
    f"IQ-TREE: {selected_model}; 1,000 UFBoot + 1,000 SH-aLRT; seed 77; at most 8 CPUs.",
    "",
    f"BAC120 terminal-cherry sister: {oldf['terminal_cherry_sister']}; support {oldf['smallest_focal_split_support_SHaLRT_UFBoot']}.",
    f"GToTree terminal-cherry sister: {newf['terminal_cherry_sister']}; support {newf['smallest_focal_split_support_SHaLRT_UFBoot']}.",
    f"Same sister: {comparison['same_terminal_cherry_sister']}.",
    f"Shared nontrivial unrooted splits: {comparison['shared_nontrivial_splits']}/{len(oldsp)} BAC120 and /{len(newsp)} GToTree; RF distance {comparison['unweighted_RF_distance']}.",
    "",
    f"BAC120 JACDCH01 split: {comparison['BAC120_family_split']['forms_unrooted_split']}, support {comparison['BAC120_family_split']['support_SHaLRT_UFBoot']}.",
    f"GToTree JACDCH01 split: {comparison['GToTree_family_split']['forms_unrooted_split']}, support {comparison['GToTree_family_split']['support_SHaLRT_UFBoot']}.",
    f"BAC120 ZC4RG19 split: {comparison['BAC120_ZC4RG19_split']['forms_unrooted_split']}, support {comparison['BAC120_ZC4RG19_split']['support_SHaLRT_UFBoot']}.",
    f"GToTree ZC4RG19 split: {comparison['GToTree_ZC4RG19_split']['forms_unrooted_split']}, support {comparison['GToTree_ZC4RG19_split']['support_SHaLRT_UFBoot']}.",
    "",
    f"Low AA occupancy (<50%, excluding separators): {', '.join(qc_summary['low_occupancy_genomes']) or 'none'}.",
    f"Below GToTree's default 50% marker retention cutoff: {', '.join(qc_summary['below_default_marker_filter']) or 'none'}.",
    f"IQ-TREE composition failures: {sum(c['chi2_composition']=='failed' for c in composition)}.",
    "",
    "Unrooted topology. Display junction is arbitrary; no outgroup or evolutionary root is inferred.",
    "The two marker schemes overlap; this comparison is not an independent statistical test of topology.",
    "Supports quantify branches within each analysis; this species tree does not infer nifHDK transfer or activity.",
    "Validated-carrier labels follow the requested reference designation and prior H/D/K screen; no new cluster validation was performed.",
]
with PdfPages(R / "SPC0077_GToTree_Bacteria_annotated.pdf") as pdf:
    for branch_lengths in [True, False]:
        t = copy.deepcopy(new)
        t.ladderize()
        if not branch_lengths:
            for c in t.find_clades():
                c.branch_length = 0 if c is t.root else 1
        fig, ax = plt.subplots(figsize=(34, 30))
        Phylo.draw(
            t,
            axes=ax,
            do_show=False,
            label_func=lambda c: labels.get(c.name, ""),
            branch_labels=lambda c: sup(c) if not c.is_terminal() else None,
            label_colors=colors,
        )
        for text in ax.texts:
            text.set_fontsize(8.3 if " | " in text.get_text() else 6.5)
            if (
                "validated carrier" in text.get_text()
                or " | SPC0077" in text.get_text()
            ):
                text.set_fontweight("bold")
        depth = max(t.depths().values())
        ax.set_xlim(-depth * 0.02, depth * 2.65)
        ax.set_yticks([])
        ax.set_ylabel("")
        ax.set_xlabel(
            "Amino-acid substitutions per site"
            if branch_lengths
            else "Cladogram; branch lengths not displayed"
        )
        if not branch_lengths:
            ax.set_xticks([])
        ax.set_title(
            "SPC0077 comparison species tree: GToTree Bacteria 74-marker workflow, 73 local genomes\nUnrooted topology; arbitrary display junction. Branch support: SH-aLRT / UFBoot.\nRed: SPC0077. Blue: four validated reference carriers. Tip fractions: post-length-filter markers / 74. * Assembly or occupancy flag.",
            fontsize=14,
        )
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)
    fig, ax = plt.subplots(figsize=(20, 14))
    ax.axis("off")
    ax.set_title("Comparison with the final 73-genome BAC120 species tree", fontsize=16)
    ax.text(0.01, 0.98, "\n\n".join(lines), va="top", fontsize=10)
    pdf.savefig(fig, bbox_inches="tight")
    plt.close(fig)
(R / "COMPARISON.md").write_text(
    "# GToTree Bacteria versus BAC120\n\n" + "\n\n".join(lines) + "\n"
)
(R / "METHODS.md").write_text(
    """# Methods and provenance

The exact 73 retained genome FASTAs from run_05_family_JACDCH01_20261110 were reused through local symlinks. Each file SHA256 was checked against the BAC120 manifest before the run and again after reporting. No genomes were downloaded, replaced or substituted. The highlighted four references and SPC0077 were verified against the previous complete H/D/K screen. The comparison tree is unrooted.

GToTree v1.8.19 official source and its exact commit are recorded in software_versions.json and run_configuration.json. The official Bacteria.hmm contains 74 profiles; the downloaded marker resource matched the upstream published MD5 15624ab137ab177d92a70f8045ccd338. Its source URL and SHA256 are recorded. Only this HMM resource was downloaded.

GToTree was run with local nucleotide FASTAs (-f), Bacteria HMMs (-H), alignment-only mode (-N), retained individual alignments (-k), and retained intermediate marker-sequence and alignment files (-d). Prodigal predicted proteins; HMMER searched with profile gathering thresholds (--cut_ga). Standard conservative single-copy selection discarded multicopy targets per genome; sequence lengths were filtered to the default median +/-20%; MUSCLE 5 aligned each marker; trimAl -automated1 trimmed each alignment. GToTree padded missing markers with gaps and concatenated the alignments. Its final alignment, including five-X separators between markers, was supplied unchanged to IQ-TREE. Partition coordinates and individual alignments are retained; no partition model was specified for inference, matching the unpartitioned BAC120 comparison.

To preserve the exact BAC120 tip set, -G 0 disabled the optional 50% marker-recovery exclusion threshold; GToTree still requires at least one usable marker. This explicit nondefault retention setting is recorded. Marker QC reports genomes that would fall below the default cutoff, actual exclusions, missing/multicopy markers, post-length-filter counts and canonical amino-acid occupancy excluding X separators. No best-hit override was used. Eight parallel jobs, one HMM thread and one MUSCLE thread per job were used, with process affinity restricted to eight CPUs.

IQ-TREE 2.4.0 used -st AA -m MFP -B 1000 -alrt 1000 -bnni -seed 77 -nt AUTO -ntmax 8. The BIC-selected model, composition checks, warnings, support files, commands and logs are retained. All branch supports are shown, including weak supports. Whole-tree comparison uses canonical nontrivial unrooted bipartitions over the identical 73 tips. SPC0077 terminal-cherry sister and smallest focal split are evaluated independently of the Newick display junction; patristic nearest tips are reported separately. The marker schemes overlap, so the result is a comparison across workflows, not an independent test of topology. nifHDK carrier labels do not establish activity or transfer.

Reproduce with run.sh in a new output directory; scripts/pipeline.py and scripts/report.py preserve all settings and commands. logs/commands.jsonl records executed workflow commands; software_versions.json records executable versions and versions-query commands. No prior BAC120 output was modified.
"""
)
(R / "README.md").write_text(
    """# SPC0077 GToTree comparison species tree

- [Placement and support comparison](COMPARISON.md)
- [Exact genome manifest and SHA256 checksums](genome_manifest.tsv)
- [SPC0077 and four highlighted references](highlighted_genomes.tsv)
- [Per-genome marker QC](marker_QC.tsv)
- [Per-marker QC](marker_by_marker_QC.tsv)
- [Marker QC summary](marker_QC_summary.json)
- [Excluded genomes](excluded_genomes.tsv)
- [Final alignment used by IQ-TREE](GToTree_Bacteria_alignment.faa)
- [Newick tree](SPC0077_GToTree_Bacteria.nwk)
- [Annotated PDF](SPC0077_GToTree_Bacteria_annotated.pdf)
- [Detailed comparison](comparison.json)
- [Methods](METHODS.md)
- [Software versions](software_versions.json)
- [Commands](logs/commands.jsonl)

GToTree marker counts, recovered marker-sequence pools, filtered/trimmed individual alignments, partitions and logs are retained under gtotree/. Full IQ-TREE inference outputs are under tree/. Source BAC120 FASTAs were reused locally without genome downloads or substitutions.
"""
)
with (R / "SHA256SUMS").open("w") as f:
    for p in sorted(R.iterdir()):
        if p.is_file() and p.name not in {"SHA256SUMS", "status.json", "pipeline.log"}:
            f.write(hashlib.sha256(p.read_bytes()).hexdigest() + "  " + p.name + "\n")
print(
    json.dumps(
        dict(model=selected_model, qc=qc_summary, comparison=comparison), indent=2
    )
)
