"""Compare the SPC0077 nif-contig depth with marker and genome coverage across samples
    and alternative hosts, writing abundance, control and correlation tables.

Usage:
    python3 05_compare_contig_coverage.py \
        --population-dir /path/to/population_dir \
        --samples /path/to/samples.tsv \
        --project-dir /path/to/project_dir \
        --output-dir /path/to/output_dir \
        --reliability-dir /path/to/reliability_dir \
        --member-dir /path/to/member_dir \
        --coassembly-fasta /path/to/coassembly_fasta

Requirements:
    Local prepare.py with Biopython, NumPy, SciPy; configured focal/marker contig
    coverage, member/host evidence and population_metrics.tsv from the existing inStrain
    audit.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Compare the SPC0077 nif-contig depth with marker and genome coverage across samples     and alternative hosts, writing abundance, control and correlation tables.')
    parser.add_argument("--population-dir", required=True, help='Population run directory containing profiles, QC and saved summaries.', metavar="PATH")
    parser.add_argument("--samples", required=True, help='Samples path.', metavar="PATH")
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--reliability-dir", required=True, help='Reliability dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--member-dir", required=True, help='Member dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--minimap2", default='minimap2', help='Minimap2 path.', metavar="PATH")
    parser.add_argument("--skani", default='skani', help='Skani path.', metavar="PATH")
    parser.add_argument("--samtools", default='samtools', help='Samtools path.', metavar="PATH")
    parser.add_argument("--coassembly-fasta", required=True, help='Coassembly fasta path.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.
# Paths are supplied by this script's command-line arguments.

import importlib as _script_imports
_shared_paths = _script_imports.import_module('05_host_prepare')
_shared_paths.configure(_cli)
import importlib as _script_imports
_imported_module = _script_imports.import_module('05_host_prepare')
globals().update({name: getattr(_imported_module, name) for name in getattr(_imported_module, "__all__", [key for key in vars(_imported_module) if not key.startswith("_")])})
import numpy as np
from scipy.stats import spearmanr

V = _hg_Path(_cli.population_dir)
markers = {r["contig"] for r in read(P / "host/reliable_marker_contigs.tsv")}
F = "SPC0077~GP3_contig_00142475"
rows = []
controls = []
manifest = []
initial = {}
for meta in read(
    _hg_Path(_cli.samples)
):
    s = meta["sample_id"]
    profile = "coverm-genome." + s + "_forward_paired.fq.gz.IS"
    p = V / "01_profiles" / profile / "output" / (profile + "_scaffold_info.tsv")
    print("Abundance", s, flush=True)
    st = p.stat()
    manifest.append(
        dict(
            path=str(p),
            bytes=st.st_size,
            mtime_ns=st.st_mtime_ns,
            role="existing scaffold summary",
        )
    )
    subset = []
    f = None
    with p.open() as h:
        for x in csv.DictReader(h, delimiter="\t"):
            if x["scaffold"] == F:
                f = x
            elif x["scaffold"].startswith("SPC0077~"):
                subset.append(x)
    if f is None:
        continue
    ms = [x for x in subset if x["scaffold"].split("~", 1)[1] in markers]

    def mean(rs, key):
        den = sum(int(x["length"]) for x in rs)
        return (
            sum(float(x[key]) * int(x["length"]) for x in rs) / den
            if den
            else float("nan")
        )

    bg = mean(ms, "coverage")
    rest = mean(subset, "coverage")
    fc = float(f["coverage"])
    row = dict(
        sample=s,
        site=meta["site"],
        focal_depth=fc,
        focal_breadth=float(f["breadth"]),
        focal_breadth_ge5=float(f["breadth_minCov"]),
        marker_depth=bg,
        marker_breadth=mean(ms, "breadth"),
        marker_breadth_ge5=mean(ms, "breadth_minCov"),
        markers_observed=len(ms),
        marker_bp=sum(int(x["length"]) for x in ms),
        rest_genome_depth=rest,
        rest_genome_breadth=mean(subset, "breadth"),
        ratio_to_markers=fc / bg if bg > 0 else "NA",
        ratio_to_rest=fc / rest if rest > 0 else "NA",
        focal_well_covered_genome_low=bool(
            fc >= 5
            and float(f["breadth"]) >= 0.8
            and (bg < 1 or mean(ms, "breadth") < 0.2)
        ),
        low_marker_coverage=bool(bg < 5),
    )
    rows.append(row)
    for x in ms:
        controls.append(
            dict(
                sample=s,
                contig=x["scaffold"],
                length=int(x["length"]),
                depth=float(x["coverage"]),
                breadth=float(x["breadth"]),
                ratio_to_marker_background=(
                    float(x["coverage"]) / bg if bg > 0 else "NA"
                ),
            )
        )
write("abundance_by_sample.tsv", rows)
write("ordinary_marker_contig_abundance.tsv", controls)
write("abundance_input_manifest.tsv", manifest)
# Pairwise-complete comparisons, including low-coverage samples explicitly.
pop = read(V / "population_reporting_audit/population_metrics.tsv")
lookup = {(r["cluster"], r["sample"]): r for r in pop}
out = []
long = []
for sid in sorted({r["cluster"] for r in pop}):
    pairs = []
    for x in rows:
        q = lookup.get((sid, x["sample"]))
        if q is None:
            continue
        try:
            y = (
                float(x["rest_genome_depth"])
                if sid == "SPC0077"
                else float(q["coverage_mean"])
            )
        except ValueError:
            continue
        pairs.append((x["focal_depth"], y))
    if len(pairs) < 3:
        continue
    a, b = np.array(pairs).T
    rho = (
        float(spearmanr(a, b).correlation)
        if np.ptp(a) > 0 and np.ptp(b) > 0
        else float("nan")
    )
    use = (a >= 1) & (b >= 1)
    lr = np.log2(a[use] / b[use])
    out.append(
        dict(
            cluster=sid,
            samples=len(pairs),
            spearman=rho,
            samples_both_ge1=int(use.sum()),
            median_log2_depth_ratio=float(np.median(lr)) if len(lr) else "NA",
            median_abs_log2_ratio_residual=(
                float(np.median(np.abs(lr - np.median(lr)))) if len(lr) else "NA"
            ),
        )
    )
out.sort(key=lambda x: -x["spearman"] if np.isfinite(x["spearman"]) else 2)
write("candidate_host_correlations.tsv", out)
for x in rows:
    for sid in ["SPC0077"] + [r["cluster"] for r in out if r["cluster"] != "SPC0077"][
        :5
    ]:
        q = lookup.get((sid, x["sample"]), {})
        long.append(
            dict(
                sample=x["sample"],
                cluster=sid,
                focal_depth=x["focal_depth"],
                candidate_depth=(
                    x["rest_genome_depth"]
                    if sid == "SPC0077"
                    else q.get("coverage_mean", "NA")
                ),
                candidate_breadth=(
                    x["rest_genome_breadth"]
                    if sid == "SPC0077"
                    else q.get("breadth", "NA")
                ),
            )
        )
write("leading_candidate_host_abundance.tsv", long)
print("ABUNDANCE_COMPLETE", flush=True)
