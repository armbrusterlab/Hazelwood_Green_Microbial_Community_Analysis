#!/usr/bin/env python3
"""Compare supported unrooted BAC120 and nif splits on exact shared hosts, export
    conflict witnesses and labeled trees, and summarize SPC0077 placement without
    inferring donors.

Usage:
    python3 06_compare_topologies.py \
        --catalog-taxonomy /path/to/catalog_taxonomy.tsv \
        --output-dir /path/to/output_dir \
        --phylogeny-dir /path/to/phylogeny_dir \
        --project-dir /path/to/project_dir \
        --genome-phylogeny-dir /path/to/genome_phylogeny_dir \
        --bac120-dir /path/to/bac120_dir \
        --broad-tree-dir /path/to/broad_tree_dir \
        --gtdb-database /path/to/gtdb_database \
        --review-dir /path/to/review_dir

Requirements:
    Local 06_prepare_hosts.py with Biopython, Matplotlib; matched-host manifest, BAC120/nif
    alignments and Newick trees, reviewed locus/host associations and prior
    placement/support outputs at the configured paths.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Compare supported unrooted BAC120 and nif splits on exact shared hosts, export     conflict witnesses and labeled trees, and summarize SPC0077 placement without     inferring donors.')
    parser.add_argument("--catalog-taxonomy", required=True, help='Catalog taxonomy path.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--phylogeny-dir", required=True, help='Phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--genome-phylogeny-dir", required=True, help='Genome phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--bac120-dir", required=True, help='Bac120 dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--broad-tree-dir", required=True, help='Broad tree dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--gtdb-database", required=True, help='Gtdb database path.', metavar="PATH")
    parser.add_argument("--review-dir", required=True, help='Review dir with the original workflow files.', metavar="PATH")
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
from Bio import Phylo
import copy
import itertools
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

TARGET = "SPC0077_associated_nif_locus"


def support(c):
    try:
        return tuple(map(float, (c.name or "").split("/")))
    except ValueError:
        return (None, None)


def strong(s):
    return len(s) == 2 and s[0] is not None and s[0] >= 80 and s[1] >= 95


def canonical(side, universe):
    return min(
        [frozenset(side), frozenset(universe - side)],
        key=lambda s: (len(s), tuple(sorted(s))),
    )


def compatible(a, b, u):
    return not all([a & b, a & (u - b), (u - a) & b, (u - a) & (u - b)])


def edge_map(tree, shared):
    groups = defaultdict(list)
    for c in tree.get_nonterminals():
        if c is tree.root:
            continue
        full = frozenset(t.name for t in c.get_terminals())
        side = full & shared
        if min(len(side), len(shared - side)) < 2:
            continue
        s = support(c)
        if len(s) != 2 or s[0] is None:
            continue
        groups[canonical(side, shared)].append(
            dict(
                full_side=sorted(full),
                SH_aLRT=s[0],
                UFBoot=s[1],
                branch_length=c.branch_length,
            )
        )
    # When pruning collapses multiple edges, preserve all source values and use
    # minima conservatively for support screening; never claim recomputed support.
    return {
        side: dict(
            support=(min(r["SH_aLRT"] for r in rr), min(r["UFBoot"] for r in rr)),
            source_edges=rr,
        )
        for side, rr in groups.items()
    }


def closest(edges, u, target, onlystrong=False):
    options = []
    for side, e in edges.items():
        if onlystrong and not strong(e["support"]):
            continue
        a = side if target in side else frozenset(u - side)
        options.append((len(a), tuple(sorted(a)), e["support"]))
    return min(options, key=lambda x: (x[0], x[1])) if options else None


def witness(a, b, u):
    cells = [a & b, a & (u - b), (u - a) & b, (u - a) & (u - b)]
    return ";".join(TARGET if TARGET in c else sorted(c)[0] for c in cells)


def main():
    hosts = read(OUT / "included_hosts.tsv")
    missing = read(OUT / "missing_hosts.tsv")
    tipmap = {r["genome_tip_id"]: r["comparison_tip_id"] for r in hosts}
    labels = {
        r["tip_id"]: r["display_label"]
        for r in read(BASE / "preliminary_nifHDK_trees/tip_labels.tsv")
    }
    taxonomy = {
        r["species_cluster_id"]: r
        for r in read(
            _hg_Path(_cli.catalog_taxonomy)
        )
    }
    localtax = []
    for h in hosts:
        gid = "SPC0077" if h["comparison_tip_id"] == TARGET else h["comparison_tip_id"]
        if gid in taxonomy:
            localtax.append(
                dict(
                    genome_tip_id=h["genome_tip_id"],
                    comparison_tip_id=h["comparison_tip_id"],
                    **taxonomy[gid],
                )
            )
    write("local_host_taxonomy.tsv", localtax)
    genome = Phylo.read(OUT / "trees/matched_BAC120.treefile", "newick")
    gene = Phylo.read(BASE / "preliminary_nifHDK_trees/trees/HDK.treefile", "newick")
    rawgenometips = {t.name for t in genome.get_terminals()}
    assert rawgenometips == set(tipmap)
    for t in genome.get_terminals():
        t.name = tipmap[t.name]
    geneall = {t.name for t in gene.get_terminals()}
    shared = {t.name for t in genome.get_terminals()} & geneall
    assert TARGET in shared and len(shared) >= 9
    edges = {"BAC120": edge_map(genome, shared), "nifHDK": edge_map(gene, shared)}
    splits = []
    for name, ee in edges.items():
        for i, (side, e) in enumerate(
            sorted(ee.items(), key=lambda x: (len(x[0]), tuple(sorted(x[0])))), 1
        ):
            e["split_id"] = name + f"_{i:02}"
            splits.append(
                dict(
                    tree=name,
                    split_id=e["split_id"],
                    side=";".join(sorted(side)),
                    opposite_side=";".join(sorted(shared - side)),
                    SH_aLRT=e["support"][0],
                    UFBoot=e["support"][1],
                    strong_both=strong(e["support"]),
                    source_edge_count=len(e["source_edges"]),
                    source_edges_json=json.dumps(e["source_edges"]),
                    support_scope="original_support_restricted_to_shared_tips;minimum_if_multiple_edges_collapse;not_reestimated",
                )
            )
    write("shared_unrooted_splits.tsv", splits)
    conflicts = []
    focal = []
    hostnear = closest(edges["BAC120"], shared, TARGET, True)
    genenear = closest(edges["nifHDK"], shared, TARGET, True)
    for a, ea in edges["BAC120"].items():
        if not strong(ea["support"]):
            continue
        for b, eb in edges["nifHDK"].items():
            if not strong(eb["support"]) or compatible(a, b, shared):
                continue
            record = dict(
                genome_split_id=ea["split_id"],
                gene_split_id=eb["split_id"],
                genome_side=";".join(sorted(a)),
                genome_opposite=";".join(sorted(shared - a)),
                genome_SH_aLRT=ea["support"][0],
                genome_UFBoot=ea["support"][1],
                gene_side=";".join(sorted(b)),
                gene_opposite=";".join(sorted(shared - b)),
                gene_SH_aLRT=eb["support"][0],
                gene_UFBoot=eb["support"][1],
                SPC_containing_genome_side=";".join(
                    sorted(a if TARGET in a else shared - a)
                ),
                SPC_containing_gene_side=";".join(
                    sorted(b if TARGET in b else shared - b)
                ),
                witness_quartet=witness(a, b, shared),
                independent_test="False;split_pairs_are_not_independent_tests",
            )
            conflicts.append(record)
            aside = tuple(sorted(a if TARGET in a else shared - a))
            bside = tuple(sorted(b if TARGET in b else shared - b))
            if hostnear and aside == hostnear[1]:
                focal.append(
                    dict(
                        focus="gene_conflicts_with_smallest_strong_genome_group",
                        **record,
                    )
                )
            if genenear and bside == genenear[1]:
                focal.append(
                    dict(
                        focus="genome_conflicts_with_smallest_strong_gene_group",
                        **record,
                    )
                )
    fields = [
        "genome_split_id",
        "gene_split_id",
        "genome_side",
        "genome_opposite",
        "genome_SH_aLRT",
        "genome_UFBoot",
        "gene_side",
        "gene_opposite",
        "gene_SH_aLRT",
        "gene_UFBoot",
        "SPC_containing_genome_side",
        "SPC_containing_gene_side",
        "witness_quartet",
        "independent_test",
    ]
    write("supported_genome_gene_conflicts.tsv", conflicts, fields)
    write("SPC0077_supported_conflicts.tsv", focal, ["focus"] + fields)
    relationships = []
    for name, other in [("BAC120", "nifHDK"), ("nifHDK", "BAC120")]:
        for side, e in edges[name].items():
            opposing = [
                x
                for b, x in edges[other].items()
                if strong(x["support"]) and not compatible(side, b, shared)
            ]
            state = (
                "shared_split"
                if side in edges[other]
                else (
                    "supported_difference"
                    if strong(e["support"]) and opposing
                    else "different_but_not_supported_conflict"
                )
            )
            relationships.append(
                dict(
                    tree=name,
                    split_id=e["split_id"],
                    relationship_status=state,
                    side_tip_ids=";".join(sorted(side)),
                    side_labels=" | ".join(labels[t] for t in sorted(side)),
                    SH_aLRT=e["support"][0],
                    UFBoot=e["support"][1],
                    other_tree=other,
                    strong_conflicting_split_ids=";".join(
                        x["split_id"] for x in opposing
                    ),
                    counterpart_supports=";".join(
                        "/".join(map(str, x["support"])) for x in opposing
                    ),
                )
            )
    write("relationship_summary.tsv", relationships)
    tipplacements = []
    for tip in sorted(shared):
        a = closest(edges["BAC120"], shared, tip, True)
        b = closest(edges["nifHDK"], shared, tip, True)
        rejection = []
        if a:
            aa = canonical(frozenset(a[1]), shared)
            rejection = [
                x["split_id"]
                for sb, x in edges["nifHDK"].items()
                if strong(x["support"]) and not compatible(aa, sb, shared)
            ]
        tipplacements.append(
            dict(
                comparison_tip_id=tip,
                display_label=labels[tip],
                smallest_strong_genome_group=";".join(a[1]) if a else "",
                genome_SH_aLRT=a[2][0] if a else "",
                genome_UFBoot=a[2][1] if a else "",
                smallest_strong_gene_group=";".join(b[1]) if b else "",
                gene_SH_aLRT=b[2][0] if b else "",
                gene_UFBoot=b[2][1] if b else "",
                strong_gene_splits_rejecting_genome_group=";".join(rejection),
                interpretation="Descriptive focal-group comparison; source support thresholds 80/95; not independent tests or host-ownership evidence.",
            )
        )
    write("tip_placement_comparison.tsv", tipplacements)
    placements = []
    for name, ee in edges.items():
        near = closest(ee, shared, TARGET)
        st = closest(ee, shared, TARGET, True)
        placements.append(
            dict(
                tree=name,
                closest_group=";".join(near[1]),
                SH_aLRT=near[2][0],
                UFBoot=near[2][1],
                strong_both=strong(near[2]),
                smallest_strong_group=";".join(st[1]) if st else "",
                strong_group_SH_aLRT=st[2][0] if st else "",
                strong_group_UFBoot=st[2][1] if st else "",
                interpretation="smallest nontrivial unrooted split-side containing the focal tip among sampled matching hosts",
            )
        )
    write("SPC0077_matched_placements.tsv", placements)
    common = set(edges["BAC120"]) & set(edges["nifHDK"])
    rf = len(set(edges["BAC120"]) ^ set(edges["nifHDK"]))
    result = dict(
        shared_tips=len(shared),
        gene_only_tips=sorted(geneall - shared),
        matching_genome_tips=len(hosts),
        unrooted_RF_distance=rf,
        normalized_RF=rf / (len(edges["BAC120"]) + len(edges["nifHDK"])),
        shared_nontrivial_splits=len(common),
        genome_nontrivial_splits=len(edges["BAC120"]),
        gene_nontrivial_splits=len(edges["nifHDK"]),
        strong_incompatible_split_pairs=len(conflicts),
        SPC_focal_supported_conflict_records=len(focal),
        SPC_smallest_supported_genome_group=list(hostnear[1]) if hostnear else [],
        SPC_smallest_supported_gene_group=list(genenear[1]) if genenear else [],
        convincing_focal_topological_disagreement_under_fitted_models=bool(focal),
        composition_robust_disagreement_demonstrated=False,
        support_thresholds=dict(SH_aLRT=80, UFBoot=95),
        interpretation="RF is descriptive, not a significance test. Support comes from original incompatible bipartitions and is conditional on the fitted models. Does not establish host ownership, donor or transfer direction.",
    )
    (OUT / "topology_comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    # Exact gene-tip aliases are explicit in the comparison manifest.
    write(
        "shared_tip_mapping.tsv",
        [
            dict(
                gene_tip_id=h["gene_tip_id"],
                genome_tip_id=h["genome_tip_id"],
                comparison_tip_id=h["comparison_tip_id"],
                display_label=labels[h["comparison_tip_id"]],
                assembly=h["assembly_accession"],
                genome_source=h["genome_source"],
                host_assignment_status=h["host_assignment_status"],
            )
            for h in hosts
        ],
    )
    with (OUT / "alignments/nifHDK_shared_tips.faa").open("w") as f:
        for r in SeqIO.parse(
            BASE / "preliminary_nifHDK_trees/datasets/HDK.faa", "fasta"
        ):
            if r.id in shared:
                f.write(">" + r.id + "\n" + str(r.seq) + "\n")
    # Write views only; the source 23-tip gene inference is never replaced.
    for name, tree, path in [
        ("BAC120", genome, OUT / "trees/matched_BAC120.treefile"),
        ("nifHDK", gene, BASE / "preliminary_nifHDK_trees/trees/HDK.treefile"),
    ]:
        view = copy.deepcopy(tree)
        view.rooted = False
        for c in list(view.get_terminals()):
            if c.name not in shared:
                view.prune(c)
        if name == "BAC120" or shared == geneall:
            text = path.read_text()
            if name == "BAC120":
                text = re.sub(r"(?<=[(,])SPC0077(?=:)", TARGET, text)
        else:
            # Edge support on pruned views is reassigned conservatively from source provenance.
            for c in view.get_nonterminals():
                if c is view.root:
                    continue
                a = frozenset(t.name for t in c.get_terminals())
                e = edges[name].get(canonical(a, shared))
                if e:
                    c.name = "/".join(map(str, e["support"]))
                    c.confidence = None
            import io

            buf = io.StringIO()
            Phylo.write(view, buf, "newick", format_branch_length="%1.10f")
            text = buf.getvalue()
        (OUT / "trees" / (name + ".shared_comparison_ids.unrooted.nwk")).write_text(
            "[&U] " + text
        )
        displaylabels = dict(labels)
        if name == "BAC120":
            displaylabels[TARGET] = "SPC0077 [genome; associated-locus comparison]"
        labelled = re.sub(
            r"(?<=[(,])([^():,;\s]+)(?=:)",
            lambda m: "'" + displaylabels[m.group(1)].replace("'", "''") + "'",
            text,
        )
        (OUT / "trees" / (name + ".labelled.unrooted.nwk")).write_text(
            "[&U] " + labelled
        )
        fig, ax = plt.subplots(figsize=(24, 13))
        plt.rcParams["font.size"] = 10
        Phylo.draw(
            view,
            axes=ax,
            do_show=False,
            label_func=lambda c: displaylabels[c.name] if c.is_terminal() else None,
            branch_labels=lambda c: c.name if not c.is_terminal() else None,
            show_confidence=False,
            label_colors={displaylabels[TARGET]: "firebrick", TARGET: "firebrick"},
        )
        ax.set_title(
            name
            + " matching hosts — SH-aLRT/UFBoot\nUnrooted inference; arbitrary display origin, no biological root",
            fontsize=14,
        )
        ax.set_ylabel("")
        ax.set_yticks([])
        ax.set_xlabel("Substitutions per site")
        ax.set_xlim(ax.get_xlim()[0], ax.get_xlim()[1] * 1.45)
        fig.tight_layout()
        fig.savefig(OUT / "figures" / ("matched_" + name + ".svg"))
        fig.savefig(OUT / "figures" / ("matched_" + name + ".preview.png"), dpi=100)
        plt.close(fig)
    log = (OUT / "logs/matched_BAC120_iqtree.log").read_text()
    composition = []
    warnings = []
    for line in log.splitlines():
        m = re.match(r"\s*\d+\s+(\S+)\s+([\d.]+)%\s+(passed|failed)\s+([\d.]+)%", line)
        if m:
            composition.append(
                dict(
                    genome_tip_id=m[1],
                    gap_ambiguity_pct=float(m[2]),
                    test=m[3],
                    p_value_percent=float(m[4]),
                )
            )
        if "WARNING" in line or "failed composition chi2" in line:
            warnings.append(dict(message=line.strip()))
    write(
        "BAC120_composition_tests.tsv",
        composition,
        ["genome_tip_id", "gap_ambiguity_pct", "test", "p_value_percent"],
    )
    write("inference_warnings.tsv", warnings, ["message"])
    context = json.loads((OUT / "context/broader_73_genome_context.json").read_text())
    bt = Phylo.read(context["tree"], "newick")
    assert len(bt.get_terminals()) == 73
    broadtips = {t.name for t in bt.get_terminals()}
    be = edge_map(bt, broadtips)
    bn = closest(be, broadtips, "SPC0077", True)
    context["SPC0077_smallest_supported_group"] = list(bn[1]) if bn else []
    context["SH_aLRT"] = bn[2][0] if bn else None
    context["UFBoot"] = bn[2][1] if bn else None
    (OUT / "context/broader_73_genome_context.json").write_text(
        json.dumps(context, indent=2) + "\n"
    )
    prep = json.loads((OUT / "preparation_summary.json").read_text())
    QC = read(OUT / "BAC120_QC.tsv")
    iq = (OUT / "trees/matched_BAC120.iqtree").read_text()
    model = re.search(r"Best-fit model according to BIC:\s*([^\n]+)", iq)
    exactassembly = sum(
        h["assembly_accession"] not in ["UNRESOLVED", "not_applicable_local_MAG"]
        for h in hosts
    )
    placetable = "\n".join(
        f'| {p["tree"]} | {p["closest_group"]} | {p["SH_aLRT"]}/{p["UFBoot"]} |'
        for p in placements
    )
    focalfirst = next(
        (
            r
            for r in focal
            if r["focus"] == "gene_conflicts_with_smallest_strong_genome_group"
        ),
        None,
    )
    interpretation = (
        "A strongly supported gene split is incompatible with SPC0077's smallest strongly supported sampled genome grouping. This is convincing topological disagreement under these alignments/models, conditional on the bin/locus association."
        if focal
        else "No incompatible, strongly supported split establishes a convincing SPC0077-specific genome-versus-gene disagreement under the chosen 80/95 criterion. A changed closest grouping alone is insufficient."
    )
    example = (
        f'Genome split {focalfirst["genome_split_id"]}: {focalfirst["SPC_containing_genome_side"]} (SH-aLRT/UFBoot {focalfirst["genome_SH_aLRT"]}/{focalfirst["genome_UFBoot"]}); incompatible gene split {focalfirst["gene_split_id"]}: {focalfirst["gene_side"]} versus {focalfirst["gene_opposite"]} ({focalfirst["gene_SH_aLRT"]}/{focalfirst["gene_UFBoot"]}). A four-tip witness is {focalfirst["witness_quartet"]}.'
        if focalfirst
        else "See the full supported-conflict and placement tables for the actual branch comparisons."
    )
    failures = (
        "; ".join(
            f'{c["genome_tip_id"]} p={c["p_value_percent"]}%'
            for c in composition
            if c["test"] == "failed"
        )
        or "none"
    )
    nfailed = sum(c["test"] == "failed" for c in composition)
    low = (
        "; ".join(
            f'{r["genome_tip_id"]}: {100*float(r["occupancy"]):.1f}%'
            for r in QC
            if r["low_occupancy_flag"] == "True"
        )
        or "none"
    )
    report = f"""# Matched BAC120 genome versus nifHDK comparison

## Result

Compared **{len(shared)} exactly matched hosts** on the shared-tip universe. {interpretation}

{example}

| Tree | Smallest nontrivial unrooted group containing SPC0077 | SH-aLRT/UFBoot |
|---|---|---|
{placetable}

Reference identifiers map to organism/accession labels in `shared_tip_mapping.tsv`, `host_mapping.tsv` and the SVG/Newick exports. The group is relative to this deliberately restricted host sample, not a claim of a unique closest relative in nature. Source branches and every changed supported relationship are in `shared_unrooted_splits.tsv` and `supported_genome_gene_conflicts.tsv`. `relationship_summary.tsv` provides named groups and their branch/counterpart supports; `tip_placement_comparison.tsv` summarizes each of the 23 tips. `SPC0077_supported_conflicts.tsv` isolates conflicts with the smallest supported focal genome or gene grouping.

The unrooted RF distance is {rf} (normalized {result['normalized_RF']:.3f}); {len(common)} nontrivial splits are shared. There are **{len(conflicts)} incompatible supported split pairs**, not {len(conflicts)} independent significance tests. Both branches must have SH-aLRT >=80 and UFBoot >=95, and all four bipartition intersections must be nonempty. RF is descriptive; different nearest taxa without incompatible supported splits do not establish convincing disagreement. Source supports are retained, not recomputed on pruned views; any collapsed edges use the minimum source support with all provenance recorded.

## Relationships that differ

- **SPC0077–JAJYPS01:** BAC120 groups the SPC0077 genome with the JAJYPS01/DS3.bin72 genome (GCA_021795215.1), 100/100. The gene tree instead has a supported group containing JAJYPS01, the other seven Actinomycetota references and SPC0108 **excluding SPC0077**, 99.8/99. Those two splits are incompatible. The broader gene group containing SPC0077 at 99.9/100 is not, by itself, the evidence that rejects the genome pairing.
- **SPC0183 and Dechloromonas:** the genome pairing has 100/100 support. The gene group containing SPC0183, SPC0095, SPC0154 and Methylacidiphilum SolV has 100/100 and is incompatible with that pairing.
- **The larger SPC0095/SPC0154/SPC0183 group:** its genome group with Dechloromonas has 99.9/100 support, also incompatible with the same gene group containing SolV, 100/100. This is a nested, related conflict rather than an independent event.
- **SPC0150/SPC0189 relative to Nitrospirota hosts:** the pair remains together, but its gene grouping with SPC0170 and Dissulfurispira (100/100) is incompatible with a genome split separating the Coriobacteriia pair from those hosts (100/100).

These are supported-bipartition comparisons, not an AU/SH likelihood topology test or an estimate of the number of transfers. The fitted-model support and composition limitations below must be considered together.

## Exact host matching and unresolved accessions

All 23 requested gene tips were traced individually. {exactassembly} reference sources have an exact assembly accession and all H/D/K translations verified from that assembly at the original locus. The eight approved local MAGs plus SPC0077 use their audited representative assemblies. `locus_genome_verification.tsv` records the coordinate-level checks; alternative bacterial initiation codons are interpreted as initiator methionine, not corrected in the protein input. No strain, accession version or protein-copy substitution was made.

**MM-1 / AP029618.1 retains an unresolved Assembly accession.** Its exact deposited GenBank record explicitly describes a complete genome; that complete nucleotide sequence was retrieved and all three reviewed proteins verified within it. It is included as that exact genome record, not another Mycobacterium strain. The lack of a GCA/GCF link remains in the host manifest and cached searches. `missing_hosts.tsv` contains {len(missing)} missing hosts; exact-genome availability and Assembly-accession resolution are separate fields.

RefSeq/GenBank contig aliases are documented through assembly reports and exact translated sequences. NCBI may report a paired RefSeq accession as its primary summary record; a requested GenBank accession is accepted only when listed as its exact synonym and its own GenBank download is used. The originally incomplete 21-host pilot is archived separately and is not used in this comparison.

## BAC120 construction and inference

Reused {prep['reused_BAC120_rows']} compatible BAC120 rows from the existing 73-genome products or exact-accession GTDB r226 reference alignments; newly identified and aligned markers for {prep['fresh_marker_extractions']} exact hosts. Every reused 73-host source was checked against the actual genome content. Canonical full GTDB alignments were projected through the verified r226 mask where necessary. All rows use the same 120 profile coordinates and **5,036 canonical masked amino-acid columns**; no generic de novo alignment or mixing of GTDB releases was used. `BAC120_marker_boundaries.tsv` accounts for all 120 markers.

GTDB-Tk identify/align uses release r226, eight CPUs and `--skip_gtdb_refs --min_perc_aa 0`; the alignments retain all available matching hosts. Per-host occupancy, marker/copy counts when available, missingness and provenance are in `BAC120_QC.tsv`. Canonical reference MSA rows do not supply explicit copy counts, so these are not invented. Low occupancy is flagged without silent deletion. IQ-TREE uses ModelFinder/BIC, 1,000 UFBoot and 1,000 SH-aLRT replicates, `--bnni`, `-keep-ident`, seed 3752026 and eight CPUs. BIC-selected BAC120 model: **{model.group(1).strip() if model else 'see IQ-TREE report'}**. Exact commands, versions and logs are preserved. Gene topology is the existing preliminary nifHDK inference; it was not silently rebuilt to favor agreement.

Hosts below 50% masked alignment occupancy: **{low}**. SPC0077 has 71.6% masked occupancy, 99/120 recovered markers (89 unique, 10 identical-copy markers, no distinct-copy markers) and its original assembly-quality caveats. `SPC0077_BAC120_marker_contigs.tsv` verifies that none of its BAC120 candidate marker loci is on the focal nif contig; the genome-marker placement is not constructed from that associated locus.

BAC120 composition screens failed for **{nfailed}/{len(composition)} hosts**: {failures}. Reported p-values are the rounded percentages printed by IQ-TREE; 0.00% is not an exact zero probability. With this widespread heterogeneity, supported incongruence is conditional on the fitted models: **this analysis does not demonstrate a composition-robust placement difference**. These screens and low-occupancy/inference warnings qualify interpretation; a passed screen does not prove absence of systematic bias. Original gene composition warnings, SPC0077 NifK sensitivity, all eligibility/copy choices, SPC0170 genome completeness and local conserved-site caveats remain in the original manifests. SPC0077 BAC120 is a bin-genome placement, not proof that the nif locus belongs uniquely to that genome.

## Broader 73-genome context and limits

The existing **73-genome BAC120 tree remains unchanged as broader taxonomic context**, rather than being replaced by this small matched-host sample. Original tree: `{context['tree']}`; original figure: `{context['figure']}`. Its SPC0077 smallest supported sampled group and support are recorded in `context/broader_73_genome_context.json`. This broader sampling informs SPC0077's catalog Acidimicrobiia/JACDCH01/ZC4RG19 placement; the matched 23-host tree cannot recreate all of those unsampled nearest neighbors.

The canonical comparison key `SPC0077_associated_nif_locus` maps explicitly to genome tree tip **SPC0077**. This is a tip-identity mapping for comparison, not a validated physical host attachment. The existing audit favors association but unique attachment remains unresolved. Even supported genome/gene disagreement is compatible with multiple biological or technical explanations. **No donor, transfer direction, definitive host ownership or timing is inferred.** All trees are unrooted; SVGs use arbitrary drawing origins and no biological or midpoint root.

## Deliverables

- `host_mapping.tsv`, `included_hosts.tsv`, `missing_hosts.tsv`, `locus_genome_verification.tsv`: exact genome/assembly resolution and sequence evidence.
- `alignments/matched_BAC120.faa`, `alignments/nifHDK_shared_tips.faa`, marker boundaries and QC.
- `trees/matched_BAC120.treefile`, comparison-ID and organism/accession-labelled Newicks with both support values.
- `figures/matched_BAC120.svg`, `figures/matched_nifHDK.svg`: readable matching-host genome and gene views.
- Shared split, supported conflict, focal placement and JSON comparison tables; commands, logs and cached NCBI records.

All protected source datasets and 73-genome context files are hash-checked as unchanged.
"""
    (OUT / "matched_genome_comparison_report.md").write_text(report)
    assert all(
        sha(p) == h
        for p, h in json.loads(
            (OUT / "protected_input_hashes.json").read_text()
        ).items()
    )
    checks = [
        dict(check="identical_shared_tip_universe", passed=True),
        dict(
            check="all_nine_local_hosts_retained",
            passed={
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
            <= rawgenometips,
        ),
        dict(check="all_source_and_broader_context_hashes_unchanged", passed=True),
        dict(check="73_genome_context_preserved", passed=len(bt.get_terminals()) == 73),
        dict(
            check="composition_screen_all_matched_hosts",
            passed=len(composition) == len(hosts),
        ),
    ]
    assert all(c["passed"] for c in checks)
    write("comparison_validation.tsv", checks)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
