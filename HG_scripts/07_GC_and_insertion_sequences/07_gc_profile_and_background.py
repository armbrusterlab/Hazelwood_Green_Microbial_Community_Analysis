#!/usr/bin/env python3
"""Plot focal gene coordinates and sliding-window GC, comparing the interval with the
    remaining MAG and length-matched background windows; export plotted data, figures
    and provenance.

Usage:
    python3 07_gc_profile_and_background.py \
        --genome /path/to/genome \
        --genes /path/to/genes \
        --contig CONTIG_ID \
        --interval-start 2621 \
        --interval-end 7896 \
        --out /path/to/out

Requirements:
    NumPy, Matplotlib; full MAG nucleotide FASTA (optionally gzip), gene TSV columns
    contig/gene_id/start/end/strand/label, and exact focal contig ID. All input
    coordinates are 1-based inclusive; output directory must be new.
"""

import argparse
import sys
import os
from pathlib import Path

def build_parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--genome",
        type=Path,
        required=True,
        help="Complete SPC0077 bin FASTA, optionally .gz; NOT focal contig alone",
    )
    p.add_argument(
        "--genes",
        type=Path,
        required=True,
        help="TSV: contig,gene_id,start,end,strand,label; 1-based inclusive",
    )
    p.add_argument(
        "--contig",
        required=True,
        help="Exact FASTA identifier, no automatic alias guessing",
    )
    p.add_argument(
        "--interval-start",
        type=int,
        required=True,
        help="Focal interval start, 1-based inclusive.",
    )
    p.add_argument(
        "--interval-end",
        type=int,
        required=True,
        help="Focal interval end, 1-based inclusive.",
    )
    p.add_argument(
        "--interval-label",
        default="nifHDKE interval",
        help="Label used for the focal interval.",
    )
    p.add_argument(
        "--out",
        type=Path,
        required=True,
        help="New output directory; refuses overwriting",
    )
    p.add_argument(
        "--window", type=int, default=500, help="Sliding GC-window length in bases."
    )
    p.add_argument(
        "--step", type=int, default=50, help="Sliding GC-window start spacing in bases."
    )
    p.add_argument(
        "--background-step",
        type=int,
        default=100,
        help="Start spacing for length-matched windows; overlap is descriptive, not independent replication",
    )
    p.add_argument(
        "--min-canonical-fraction",
        type=float,
        default=0.95,
        help="Minimum fraction of A/C/G/T bases for retaining a GC window.",
    )
    p.add_argument(
        "--bins",
        type=int,
        default=25,
        help="Number of bins in the GC-background histogram.",
    )
    p.add_argument(
        "--width-mm", type=float, default=150, help="Figure width in millimeters."
    )
    p.add_argument(
        "--height-mm", type=float, default=90, help="Figure height in millimeters."
    )
    p.add_argument(
        "--font", default="Nimbus Sans", help="Requested plotting font family."
    )
    p.add_argument(
        "--font-size", type=float, default=7, help="Plot text size in points."
    )
    p.add_argument("--title", default="SPC0077 nif region", help="Figure title.")
    p.add_argument(
        "--panel-label", default="D", help="Panel label printed on the figure."
    )
    p.add_argument(
        "--dpi", type=int, default=400, help="Resolution of raster figure exports."
    )
    return p

if __name__ == "__main__" and any(flag in sys.argv[1:] for flag in ("--help", "-h")):
    build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.
# Paths are supplied by this script's command-line arguments.


# Recorded focal interval: GP3_contig_00142475, positions 2621-7896 inclusive.
# Supply the existing --genome, --genes, --contig, --interval-start, --interval-end and --out arguments.

import argparse
import csv
import gzip
import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib import font_manager

COLORS = {
    "nifH": "#0072B2",
    "nifD": "#D55E00",
    "nifK": "#009E73",
    "nifE": "#CC79A7",
    "nifN": "#CC79A7",
    "nifV": "#E69F00",
}
ALLOWED = set("ACGTRYSWKMBDHVN-")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read_fasta(path):
    result, name, chunks = {}, None, []
    op = gzip.open if str(path).endswith(".gz") else open

    def commit():
        if name is not None:
            require(name not in result, f"Duplicate FASTA identifier: {name}")
            seq = "".join(chunks).upper()
            require(bool(seq), f"Empty sequence: {name}")
            require(not (set(seq) - ALLOWED), f"Unsupported DNA characters in {name}")
            result[name] = seq

    with op(path, "rt") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                commit()
                require(bool(line[1:].strip()), "Empty FASTA identifier")
                name, chunks = line[1:].split()[0], []
            else:
                require(name is not None, "Sequence precedes first FASTA header")
                chunks.append(line)
    commit()
    require(bool(result), "Empty FASTA")
    return result


def counts(seq):
    canonical = sum(seq.count(c) for c in "ACGT")
    return len(seq), canonical, seq.count("G") + seq.count("C")


def gc(seq):
    _, n, g = counts(seq)
    # Ambiguous bases are excluded from the GC denominator; no called bases yields NaN.
    return 100 * g / n if n else float("nan")


def windows(contig, seq, size, step, min_fraction):
    """Full windows only; no padding, bridging, or extra terminal windows."""
    if len(seq) < size:
        return []
    a = np.frombuffer(seq.encode("ascii"), dtype="S1")
    n = np.r_[0, np.cumsum(np.isin(a, [b"A", b"C", b"G", b"T"]))]
    g = np.r_[0, np.cumsum(np.isin(a, [b"G", b"C"]))]
    result = []
    for start in range(0, len(seq) - size + 1, step):
        called = int(n[start + size] - n[start])
        value = (
            100 * int(g[start + size] - g[start]) / called if called else float("nan")
        )
        result.append(
            dict(
                contig=contig,
                start=start + 1,
                end=start + size,
                midpoint_bp=start + (size + 1) / 2,
                canonical_bp=called,
                canonical_fraction=called / size,
                gc_percent=value,
                used=called / size >= min_fraction,
            )
        )
    return result


def tsv(path, rows, fields):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def checksum(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def plot(args, seq, genes, profile, values, summary, out):
    try:
        font_manager.findfont(args.font, fallback_to_default=False)
    except ValueError as e:
        raise ValueError(
            f"Font {args.font!r} unavailable; install it or choose --font"
        ) from e
    plt.rcParams.update(
        {
            "font.family": args.font,
            "font.size": args.font_size,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.6,
            "ytick.major.width": 0.6,
        }
    )
    fig = plt.figure(figsize=(args.width_mm / 25.4, args.height_mm / 25.4))
    grid = fig.add_gridspec(
        2,
        2,
        width_ratios=[3.4, 1.65],
        height_ratios=[1, 2.2],
        left=0.105,
        right=0.98,
        bottom=0.25,
        top=0.88,
        wspace=0.35,
        hspace=0.10,
    )
    axg = fig.add_subplot(grid[0, 0])
    ax = fig.add_subplot(grid[1, 0], sharex=axg)
    hist = fig.add_subplot(grid[:, 1])
    lo = (args.interval_start - 0.5) / 1000
    hi = (args.interval_end + 0.5) / 1000
    for target in (axg, ax):
        target.axvspan(lo, hi, color="#EEE8F3", zorder=0)
        target.set_xlim(0, len(seq) / 1000)
    axg.hlines(0, 0, len(seq) / 1000, color="#888888", lw=0.6)
    label_ends = [-float("inf")] * 3
    for gene in genes:
        left = (gene["start"] - 0.5) / 1000
        right = (gene["end"] + 0.5) / 1000
        center = (left + right) / 2
        head = min(0.12, (right - left) * 0.4)
        half = 0.12
        if gene["strand"] == "+":
            points = [
                (left, -half),
                (right - head, -half),
                (right, 0),
                (right - head, half),
                (left, half),
            ]
        else:
            points = [
                (right, -half),
                (left + head, -half),
                (left, 0),
                (left + head, half),
                (right, half),
            ]
        label = gene["label"]
        axg.add_patch(
            Polygon(
                points,
                closed=True,
                facecolor=COLORS.get(label, "#BDBDBD"),
                edgecolor="white",
                lw=0.4,
            )
        )
        # Stagger labels based on approximate text width at the chosen panel size.
        span = (
            len(label)
            * args.font_size
            * 0.58
            / 72
            * 25.4
            / (args.width_mm * 0.51)
            * len(seq)
            / 1000
        )
        lane = next(
            (i for i, x in enumerate(label_ends) if center - span / 2 > x + 0.03), None
        )
        if lane is None:
            summary["warnings"].append(
                "Dense gene labels: inspect layout; enlarge panel or shorten labels."
            )
            lane = int(np.argmin(label_ends))
        label_ends[lane] = center + span / 2
        axg.text(
            center,
            0.23 + 0.30 * lane,
            label,
            ha="center",
            va="bottom",
            fontstyle="italic" if label.lower().startswith("nif") else "normal",
            fontsize=args.font_size,
        )
    axg.set_ylim(-0.4, 1.3)
    axg.set_axis_off()
    x = [r["midpoint_bp"] / 1000 for r in profile]
    y = [r["gc_percent"] if r["used"] else np.nan for r in profile]
    ax.plot(x, y, color="#333333", lw=1)
    ax.axhline(summary["background_gc_percent"], color="#666666", ls="--", lw=0.8)
    # Short segment identifies exact interval mean without implying local plateaus.
    ax.hlines(summary["interval_gc_percent"], lo, hi, color="#7B3294", lw=1.5)
    ax.set_ylabel("GC content (%)")
    ax.set_xlabel("Contig position (kb)")
    ax.tick_params(labelsize=args.font_size, pad=2)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    finite = [v for v in y if np.isfinite(v)] + [
        summary["background_gc_percent"],
        summary["interval_gc_percent"],
    ]
    low = max(0, np.floor((min(finite) - 2) / 5) * 5)
    high = min(100, np.ceil((max(finite) + 2) / 5) * 5)
    ax.set_ylim(low, high)
    hist.hist(values, bins=args.bins, color="#D5D5D5", edgecolor="white", linewidth=0.3)
    hist.axvline(summary["interval_gc_percent"], color="#7B3294", lw=1.4)
    hist.axvline(summary["background_gc_percent"], color="#666666", ls="--", lw=0.8)
    hist.set_xlabel("Window GC (%)")
    hist.set_ylabel("Windows")
    hist.set_title(
        "Background windows\n" + f"{summary['interval_length_bp']:,} bp",
        fontsize=args.font_size,
        pad=8,
    )
    hist.tick_params(labelsize=args.font_size, pad=2)
    hist.spines[["top", "right"]].set_visible(False)
    fig.text(
        0.03, 0.95, args.panel_label, fontweight="bold", fontsize=args.font_size + 3
    )
    fig.text(0.13, 0.95, args.title, fontsize=args.font_size + 1, va="baseline")
    fig.text(
        0.105,
        0.105,
        f"{args.interval_label}: {summary['interval_gc_percent']:.2f}% GC; "
        f"remaining MAG: {summary['background_gc_percent']:.2f}% GC",
        fontsize=args.font_size,
    )
    fig.text(
        0.105,
        0.05,
        f"Background windows at or below interval GC: {summary['background_fraction_le']*100:.2f}% "
        "(descriptive)",
        fontsize=args.font_size,
    )
    for ext in ["svg", "pdf", "png"]:
        fig.savefig(out / f"panel_D.{ext}", dpi=args.dpi, facecolor="white")
    plt.close(fig)


def main():
    p = build_parser()
    a = p.parse_args()
    require(
        min(a.window, a.step, a.background_step, a.bins, a.dpi) > 0,
        "Window sizes, steps, bins and DPI must be positive",
    )
    require(
        a.width_mm >= 100 and a.height_mm >= 65 and a.font_size > 0,
        "Use width >=100 mm, height >=65 mm and positive font size",
    )
    require(0 < a.min_canonical_fraction <= 1, "Canonical fraction must be in (0,1]")
    require(not a.out.exists(), "Output directory already exists; choose a new --out")
    seqs = read_fasta(a.genome)
    require(a.contig in seqs, "Exact contig identifier not found in genome FASTA")
    seq = seqs[a.contig]
    require(
        1 <= a.interval_start <= a.interval_end <= len(seq),
        "Interval outside focal contig or invalid coordinates",
    )
    require(a.window <= len(seq), "Profile window exceeds contig length")
    fragment = seq[a.interval_start - 1 : a.interval_end]
    length = len(fragment)
    require(
        counts(fragment)[1] / length >= a.min_canonical_fraction,
        "Interval has insufficient canonical DNA",
    )
    with a.genes.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(
            {"contig", "gene_id", "start", "end", "strand", "label"}
            <= set(reader.fieldnames or []),
            "Missing gene TSV columns",
        )
        genes = []
        seen = set()
        for r in reader:
            if r["contig"] != a.contig:
                continue
            r = {
                k: r[k]
                for k in ["contig", "gene_id", "start", "end", "strand", "label"]
            }
            r["start"], r["end"] = int(r["start"]), int(r["end"])
            require(
                1 <= r["start"] <= r["end"] <= len(seq),
                "Gene coordinates invalid: " + r["gene_id"],
            )
            require(r["strand"] in ["+", "-"], "Strand must be + or -")
            require(
                r["gene_id"] and r["gene_id"] not in seen,
                "Empty or duplicate focal gene ID",
            )
            require(
                bool(r["label"].strip()),
                "Empty gene label; use gene_id for unclassified genes",
            )
            seen.add(r["gene_id"])
            genes.append(r)
    genes.sort(key=lambda r: r["start"])
    require(bool(genes), "No genes on focal contig")
    required_labels = ["nifH", "nifD", "nifK"]
    if a.interval_label == "nifHDKE interval":
        required_labels.append("nifE")
    for label in required_labels:
        hits = [r for r in genes if r["label"] == label]
        require(bool(hits), "Missing accepted " + label + " label in gene TSV")
        require(
            any(
                r["start"] >= a.interval_start and r["end"] <= a.interval_end
                for r in hits
            ),
            label + " not contained in specified interval",
        )
    bg = {c: s for c, s in seqs.items() if c != a.contig}
    require(bool(bg), "No background contigs; supply the full MAG")
    total = sum(counts(s)[1] for s in bg.values())
    require(total > 0, "No callable background DNA")
    baseline = 100 * sum(counts(s)[2] for s in bg.values()) / total
    profile = windows(a.contig, seq, a.window, a.step, a.min_canonical_fraction)
    background = [
        r
        for c, s in bg.items()
        for r in windows(c, s, length, a.background_step, a.min_canonical_fraction)
    ]
    values = np.array([r["gc_percent"] for r in background if r["used"]])
    require(
        len(values) > 0,
        "No usable length-matched background windows; inspect contig lengths and ambiguity",
    )
    locus_gc = gc(fragment)
    summary = dict(
        focal_contig=a.contig,
        focal_contig_length_bp=len(seq),
        focal_gc_percent=gc(seq),
        interval_start=a.interval_start,
        interval_end=a.interval_end,
        interval_length_bp=length,
        interval_gc_percent=locus_gc,
        background_gc_percent=baseline,
        background_assembled_bp=sum(len(s) for s in bg.values()),
        background_canonical_bp=total,
        background_contigs=len(bg),
        background_contigs_shorter_than_interval=sum(
            len(s) < length for s in bg.values()
        ),
        background_contigs_contributing_windows=len(
            {r["contig"] for r in background if r["used"]}
        ),
        background_windows_total=len(background),
        background_windows_used=len(values),
        background_fraction_lt=float(np.mean(values < locus_gc)),
        background_fraction_le=float(np.mean(values <= locus_gc)),
        background_fraction_equal=float(np.mean(values == locus_gc)),
        background_quantiles=dict(
            zip(
                ["q025", "q25", "median", "q75", "q975"],
                map(float, np.quantile(values, [0.025, 0.25, 0.5, 0.75, 0.975])),
            )
        ),
        warnings=[],
    )
    if len(values) < 100:
        summary["warnings"].append(
            "Fewer than 100 background windows: distribution is sparse."
        )
    summary["warnings"].append(
        "Overlapping windows are correlated; fractions are descriptive, not p-values."
    )
    summary["warnings"].append(
        "Length-matched distribution excludes short contigs; genome GC baseline includes them."
    )
    a.out.mkdir(parents=True, exist_ok=False)
    plot(a, seq, genes, profile, values, summary, a.out)
    fields = [
        "contig",
        "start",
        "end",
        "midpoint_bp",
        "canonical_bp",
        "canonical_fraction",
        "gc_percent",
        "used",
    ]
    tsv(a.out / "local_gc_windows.tsv", profile, fields)
    tsv(a.out / "background_gc_windows.tsv", background, fields)
    tsv(
        a.out / "genes_plotted.tsv",
        genes,
        ["contig", "gene_id", "start", "end", "strand", "label"],
    )
    (a.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    provenance = {
        "command": sys.argv,
        "parameters": {
            k: str(v) if isinstance(v, Path) else v for k, v in vars(a).items()
        },
        "inputs": {
            key: {"path": str(path.resolve()), "sha256": checksum(path)}
            for key, path in [("genome", a.genome), ("genes", a.genes)]
        },
        "python": platform.python_version(),
        "numpy": np.__version__,
        "matplotlib": matplotlib.__version__,
        "script_sha256": checksum(Path(__file__)),
        "coordinate_system": "1-based inclusive",
        "GC_denominator": "A+C+G+T; ambiguity excluded; low-canonical windows retained as unused",
        "background_sampling": "Full windows at deterministic starts 1,1+step,... within each nonfocal contig; no wrapping or concatenation",
        "interpretation": "Atypical composition does not establish HGT or contig ownership.",
    }
    (a.out / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    (a.out / "caption_notes.txt").write_text(
        f"Gene positions and GC composition of the {len(seq):,} bp focal contig. "
        f"Local GC: full {a.window} bp windows, {a.step} bp steps, plotted at window midpoints; "
        f"windows below {a.min_canonical_fraction:.0%} canonical DNA are gaps. Shading marks "
        f"{a.interval_label} ({a.interval_start:,}–{a.interval_end:,}, {length:,} bp). "
        f"Purple segment/vertical line: exact interval GC ({locus_gc:.2f}%). Dashed line: "
        f"length weighted GC of all other contigs ({baseline:.2f}%). Histogram: {len(values):,} "
        f"usable {length:,} bp windows in other contigs, step {a.background_step} bp. "
        "Overlapping windows are not independent; the cumulative fraction is descriptive. "
        "Short contigs cannot contribute length-matched windows. Gene annotations are supplied inputs, not inferred here.\n"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileNotFoundError) as e:
        raise SystemExit(str(e))
