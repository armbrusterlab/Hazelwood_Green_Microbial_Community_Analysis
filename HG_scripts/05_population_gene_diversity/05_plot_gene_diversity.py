#!/usr/bin/env python3
"""Plot per-species distributions of gene nucleotide diversity using equal-site sample
    averages, with optional accepted nifHDKE overlays and exported plotted values.

Usage:
    python3 05_plot_gene_diversity.py \
        --out /path/to/out \
        --species /path/to/species.tsv \
        --samples /path/to/samples.tsv \
        --eligibility /path/to/eligibility.tsv \
        --genes /path/to/genes.tsv \
        --diversity /path/to/diversity.tsv

Requirements:
    NumPy, Matplotlib; species_id/taxon and sample_id/site TSVs,
    species_id/sample_id/eligible table, final species_id/gene_id shared-callable gene
    set, and species_id/gene_id/sample_id/nucleotide_diversity table. Supply finite pi
    for every eligible gene/sample, including invariant sites; optional nif TSV columns
    species_id/gene_id/nif_gene.
"""

import argparse
import sys
import os
from pathlib import Path

def build_parser():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    for x in ["species", "samples", "eligibility", "genes", "diversity"]:
        p.add_argument(
            "--" + x,
            type=Path,
            help={
                "samples": "Sample metadata TSV with sample_id and site.",
                "species": "Ordered TSV of the ten selected species_id/taxon records.",
                "abundance": "Complete sample/species abundance TSV with the community denominator.",
                "eligibility": "Final sample/species eligibility TSV; explicit true/false or 1/0.",
                "genes": "Final shared-callable species_id/gene_id set.",
                "diversity": "Finite per-sample gene nucleotide-diversity values.",
            }[x],
        )
    p.add_argument(
        "--out", type=Path, required=True, help="Directory for generated results."
    )
    p.add_argument(
        "--demo",
        action="store_true",
        help="Use synthetic plotting inputs instead of study data.",
    )
    p.add_argument("--width", type=float, default=7, help="Figure width in inches.")
    p.add_argument("--height", type=float, default=4.6, help="Figure height in inches.")
    p.add_argument(
        "--font-size", type=float, default=8, help="Plot text size in points."
    )
    p.add_argument(
        "--nif-hits",
        type=Path,
        help="All accepted nifHDKE hits: species_id, gene_id, nif_gene",
    )
    return p

if __name__ == "__main__" and any(flag in sys.argv[1:] for flag in ("--help", "-h")):
    build_parser().parse_args()



# Configuration: original database/reference resources and input/output directories.
# Paths are supplied by this script's command-line arguments.

import argparse
import csv
import hashlib
import json
import math
import platform
import sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cbook import boxplot_stats


def read_tsv(path, columns):
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        if not set(columns) <= set(r.fieldnames or []):
            raise ValueError(f"{path}: need columns {columns}")
        rows = list(r)
    if not rows:
        raise ValueError(f"{path}: empty table")
    return rows


def unique(rows, key, label):
    ids = [r[key] for r in rows]
    if any(not x.strip() for x in ids) or len(set(ids)) != len(ids):
        raise ValueError(f"Duplicate/empty {label}")
    return ids


def boolean(s):
    if s.lower() in ("true", "1"):
        return True
    if s.lower() in ("false", "0"):
        return False
    raise ValueError(f"Unknown eligibility: {s!r}")


def calculate(species, samples, eligibility, genes, diversity):
    gids = unique(species, "species_id", "species ID")
    sids = unique(samples, "sample_id", "sample ID")
    if len(gids) != 10:
        raise ValueError("Exactly ten selected species required")
    if any(not r["taxon"].strip() for r in species):
        raise ValueError("Empty taxon label")
    if any(not r["site"].strip() for r in samples):
        raise ValueError("Empty site label")
    sites = {r["sample_id"]: r["site"] for r in samples}
    target = {(g, s) for g in gids for s in sids}
    elig = {}
    for r in eligibility:
        key = (r["species_id"], r["sample_id"])
        if key not in target:
            continue
        if key in elig:
            raise ValueError(f"Duplicate eligibility: {key}")
        elig[key] = boolean(r["eligible"].strip())
    if set(elig) != target:
        raise ValueError("Eligibility table lacks selected species/sample pairs")
    cohort = {g: [s for s in sids if elig[g, s]] for g in gids}
    inventory = {g: [] for g in gids}
    gene_keys = set()
    for r in genes:
        g = r["species_id"]
        gene = r["gene_id"]
        if g not in inventory:
            continue
        if not gene.strip() or (g, gene) in gene_keys:
            raise ValueError("Empty/duplicate retained gene ID")
        gene_keys.add((g, gene))
        inventory[g].append(gene)
    for g in gids:
        if (
            len(cohort[g]) < 5
            or len({sites[s] for s in cohort[g]}) < 3
            or len(inventory[g]) < 200
        ):
            raise ValueError(
                f"{g}: fails established >=5 samples, >=3 sites, >=200 shared genes. Check input provenance."
            )
    expected = {(g, gene, s) for g in gids for gene in inventory[g] for s in cohort[g]}
    values = {}
    for r in diversity:
        key = (r["species_id"], r["gene_id"], r["sample_id"])
        if key not in expected:
            continue
        if key in values:
            raise ValueError(f"Duplicate gene/sample value: {key}")
        x = float(r["nucleotide_diversity"])
        if not math.isfinite(x) or not 0 <= x <= 0.75:
            raise ValueError(
                f'Invalid nucleotide diversity {r["nucleotide_diversity"]!r}: {key}'
            )
        values[key] = x
    missing = expected - set(values)
    if missing:
        raise ValueError(
            f"{len(missing)} missing gene/sample values; example {sorted(missing)[0]}. Do not fill with zero."
        )
    means = []
    groups = {}
    summaries = []
    for g in gids:
        group = []
        for gene in inventory[g]:
            bysite = defaultdict(list)
            for s in cohort[g]:
                bysite[sites[s]].append(values[g, gene, s])
            x = float(np.mean([np.mean(v) for v in bysite.values()]))
            means.append(
                dict(
                    species_id=g,
                    gene_id=gene,
                    site_balanced_mean_pi=x,
                    n_samples=len(cohort[g]),
                    n_sites=len(bysite),
                )
            )
            group.append(x)
        groups[g] = np.array(group)
        st = boxplot_stats(group, whis=1.5, autorange=False)[0]
        summaries.append(
            dict(
                species_id=g,
                n_genes=len(group),
                n_samples=len(cohort[g]),
                n_sites=len({sites[s] for s in cohort[g]}),
                q25=st["q1"],
                median=st["med"],
                q75=st["q3"],
                lower_whisker=st["whislo"],
                upper_whisker=st["whishi"],
                minimum=min(group),
                maximum=max(group),
                outliers_not_drawn=len(st["fliers"]),
            )
        )
    return means, groups, summaries


def prepare_highlights(species, means, groups, hits):
    selected = {r["species_id"] for r in species}
    lookup = {(r["species_id"], r["gene_id"]): r for r in means}
    seen = set()
    audit = []
    for r in hits:
        g = r["species_id"]
        gene = r["gene_id"]
        name = r["nif_gene"]
        if g not in selected:
            continue
        if name not in ("nifH", "nifD", "nifK", "nifE"):
            raise ValueError(f"Unsupported nif_gene: {name}")
        key = (g, gene)
        if not gene.strip() or key in seen:
            raise ValueError(f"Empty/duplicate nif gene: {key}")
        seen.add(key)
        row = dict(
            species_id=g,
            gene_id=gene,
            nif_gene=name,
            diversity_status="not_in_shared_callable_set",
            site_balanced_mean_pi="",
            percentile_of_gene_mean="",
        )
        if key in lookup:
            x = lookup[key]["site_balanced_mean_pi"]
            v = groups[g]
            # Same average-rank convention, now applied to aggregated gene means.
            percentile = (float(np.sum(v < x)) + 0.5 * float(np.sum(v == x))) / len(v)
            row.update(
                diversity_status="plotted",
                site_balanced_mean_pi=x,
                percentile_of_gene_mean=percentile,
            )
        audit.append(row)
    return audit


def draw(species, groups, summaries, out, width, height, font_size, demo, highlights):
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [
                "Nimbus Sans",
                "Arial",
                "Helvetica",
                "Liberation Sans",
                "DejaVu Sans",
            ],
            "font.size": font_size,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )
    fig, ax = plt.subplots(figsize=(width, height))
    labels = [
        f"{r['species_id']} [{s['n_samples']}]\n{r['taxon']}"
        for r, s in zip(species, summaries)
    ]
    ax.boxplot(
        [groups[r["species_id"]] for r in species],
        positions=range(1, 11),
        widths=0.55,
        whis=1.5,
        showfliers=False,
        showmeans=False,
        patch_artist=True,
        boxprops=dict(facecolor="#dddddd", edgecolor="#555555", linewidth=0.8),
        medianprops=dict(color="#222222", linewidth=1.2),
        whiskerprops=dict(color="#555555", linewidth=0.8),
        capprops=dict(color="#555555", linewidth=0.8),
    )
    position = {r["species_id"]: i + 1 for i, r in enumerate(species)}
    styles = {
        "nifH": ("#0072B2", "o", -0.21),
        "nifD": ("#D55E00", "s", -0.07),
        "nifK": ("#009E73", "^", 0.07),
        "nifE": ("#CC79A7", "D", 0.21),
    }
    plotted = [r for r in highlights if r["diversity_status"] == "plotted"]
    for name, (color, marker, offset) in styles.items():
        subset = [r for r in plotted if r["nif_gene"] == name]
        if not subset:
            continue
        ax.scatter(
            [position[r["species_id"]] + offset for r in subset],
            [r["site_balanced_mean_pi"] for r in subset],
            s=30,
            c=color,
            marker=marker,
            edgecolors="white",
            linewidths=0.5,
            zorder=5,
            label=name,
        )
    if plotted:
        ax.legend(
            loc="lower right",
            bbox_to_anchor=(1, 1.01),
            frameon=False,
            ncol=4,
            fontsize=font_size - 1,
            handletextpad=0.3,
            columnspacing=0.8,
        )
    # Keep highlighted genes visible even outside the ordinary boxplot whiskers.
    if plotted:
        upper = max(
            ax.get_ylim()[1], max(r["site_balanced_mean_pi"] for r in plotted) * 1.12
        )
        ax.set_ylim(top=upper)
    ax.set_xticks(range(1, 11), labels, rotation=60, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", length=0, pad=4)
    ax.set_ylabel("Mean gene nucleotide diversity (π)")
    ax.set_ylim(bottom=-0.025 * ax.get_ylim()[1] if plotted else 0)
    ax.set_xlim(0.35, 10.65)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#eeeeee", linewidth=0.6)
    ax.set_axisbelow(True)
    fig.text(
        0.02, 0.97, "B", ha="left", va="top", fontsize=font_size + 3, fontweight="bold"
    )
    if demo:
        fig.text(
            0.02,
            0.015,
            "ILLUSTRATIVE DATA ONLY.",
            fontsize=max(6, font_size - 1),
            color="#555555",
        )
    fig.subplots_adjust(left=0.14, right=0.98, bottom=0.40, top=0.90)
    # Check that long taxonomic labels fit rather than silently clipping them.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bounds = fig.bbox
    for obj in [*ax.get_xticklabels(), *ax.get_yticklabels(), ax.yaxis.label]:
        box = obj.get_window_extent(renderer)
        if box.x0 < 0 or box.y0 < 0 or box.x1 > bounds.width or box.y1 > bounds.height:
            plt.close(fig)
            raise ValueError(
                "Label exceeds figure boundary. Shorten taxon labels or increase --height/--width; do not shrink final text automatically."
            )
    for ext in ["png", "pdf", "svg"]:
        fig.savefig(out / f"panel_B.{ext}", dpi=300, facecolor="white")
    plt.close(fig)


def write_tsv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def synthetic():
    rng = np.random.default_rng(77)
    species = [
        dict(species_id=f"Demo{i+1:02d}", taxon=f"Taxon {i+1}") for i in range(10)
    ]
    samples = [
        dict(sample_id=f"S{i+1}", site=["A", "A", "A", "B", "B", "C"][i])
        for i in range(6)
    ]
    eligibility = [
        dict(species_id=g["species_id"], sample_id=s["sample_id"], eligible="true")
        for g in species
        for s in samples
    ]
    genes = []
    diversity = []
    for i, g in enumerate(species):
        for j in range(200):
            gene = f"gene{j+1}"
            genes.append(dict(species_id=g["species_id"], gene_id=gene))
            baseline = rng.gamma(2, 0.002 + i * 0.0001)
            for s in samples:
                diversity.append(
                    dict(
                        species_id=g["species_id"],
                        gene_id=gene,
                        sample_id=s["sample_id"],
                        nucleotide_diversity=(
                            0 if j == 0 else float(baseline * rng.uniform(0.5, 1.5))
                        ),
                    )
                )
    return species, samples, eligibility, genes, diversity


def main():
    p = build_parser()
    args = p.parse_args()
    if args.out.exists():
        p.error("Output directory exists; choose a new directory")
    if min(args.width, args.height, args.font_size) <= 0:
        p.error("Dimensions/font size must be positive")
    files = ["species", "samples", "eligibility", "genes", "diversity"]
    provenance = {}
    if args.demo:
        if any(getattr(args, x) for x in files) or args.nif_hits:
            p.error("Do not mix demo and study data")
        data = synthetic()
    else:
        cols = [
            ["species_id", "taxon"],
            ["sample_id", "site"],
            ["species_id", "sample_id", "eligible"],
            ["species_id", "gene_id"],
            ["species_id", "gene_id", "sample_id", "nucleotide_diversity"],
        ]
        if not all(getattr(args, x) for x in files):
            p.error("All five input TSVs are required")
        data = tuple(read_tsv(getattr(args, x), c) for x, c in zip(files, cols))
        provenance = {
            x: {
                "path": str(getattr(args, x).resolve()),
                "sha256": hashlib.sha256(getattr(args, x).read_bytes()).hexdigest(),
            }
            for x in files
        }
    means, groups, summaries = calculate(*data)
    hits = []
    if args.demo:
        # Synthetic highlights illustrate appearance only, not study findings.
        hits = [
            dict(species_id="Demo02", gene_id=f"gene{i+1}", nif_gene=name)
            for i, name in enumerate(("nifH", "nifD", "nifK", "nifE"))
        ]
    elif args.nif_hits:
        with args.nif_hits.open(newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            if not {"species_id", "gene_id", "nif_gene"} <= set(
                reader.fieldnames or []
            ):
                raise ValueError("nif-hits requires species_id, gene_id, nif_gene")
            hits = list(reader)
        provenance["nif_hits"] = {
            "path": str(args.nif_hits.resolve()),
            "sha256": hashlib.sha256(args.nif_hits.read_bytes()).hexdigest(),
        }
    highlights = prepare_highlights(data[0], means, groups, hits)
    args.out.mkdir(parents=True)
    with (args.out / "nif_highlight_audit.tsv").open("w", newline="") as f:
        fields = [
            "species_id",
            "gene_id",
            "nif_gene",
            "diversity_status",
            "site_balanced_mean_pi",
            "percentile_of_gene_mean",
        ]
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(highlights)
    draw(
        data[0],
        groups,
        summaries,
        args.out,
        args.width,
        args.height,
        args.font_size,
        args.demo,
        highlights,
    )
    write_tsv(args.out / "gene_means.tsv", means)
    write_tsv(args.out / "boxplot_statistics.tsv", summaries)
    meta = {
        "demo": args.demo,
        "inputs": provenance,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "aggregation": "mean within each Site, then equal-weight mean across Sites; one value per retained gene",
        "n_genes": len(means),
        "n_species": len(groups),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "matplotlib": matplotlib.__version__,
        "width_inches": args.width,
        "height_inches": args.height,
        "font_size_points": args.font_size,
        "outliers_drawn": False,
        "nif_hit_input_supplied": bool(args.nif_hits),
        "nif_hits_plotted": sum(r["diversity_status"] == "plotted" for r in highlights),
        "nif_hits_without_diversity": sum(
            r["diversity_status"] != "plotted" for r in highlights
        ),
    }
    (args.out / "provenance.json").write_text(json.dumps(meta, indent=2))
    (args.out / "caption_notes.txt").write_text(
        "Each box summarizes one site-balanced mean nucleotide diversity value per retained shared-callable gene. Samples and genes are fixed by the existing analysis. Numbers in brackets are eligible sample counts, not gene counts. Boxes show the 25th and 75th percentiles; internal lines are medians. Whiskers extend to the most extreme observed values within 1.5 interquartile ranges of the box. Background individual gene points, including statistical outliers, are not displayed. Colored symbols identify accepted nifH, nifD, nifK and nifE hits with measurable diversity, including those beyond the whiskers. Horizontal offsets distinguish gene identities and have no biological meaning. Missing markers do not establish gene absence or absence of a nif cluster. Highlighted mean-diversity percentiles do not reproduce the separate recurrence analysis across samples/sites. Zero diversity values are retained. No significance tests were performed.\n"
    )
    print(f"Saved panel B and supporting summaries to {args.out}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
