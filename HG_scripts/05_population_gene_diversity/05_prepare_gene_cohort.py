#!/home/juneq/.conda/envs/instrain/bin/python
"""Assess coverage-only gene-panel feasibility and select populations using shared
    callable masks; the proteins stage verifies exact reference translations and
    annotation backgrounds.

Usage:
    python3 05_prepare_gene_cohort.py \
        --project-dir /path/to/project_dir \
        --catalog-run-dir /path/to/catalog_run_dir \
        --output-dir /path/to/output_dir \
        --annotation-dir /path/to/annotation_dir \
        feasibility

Requirements:
    NumPy, h5py, pysam, Biopython; configured inStrain coverage caches/QC tables,
    reference FASTA/GFF/index, sample metadata, existing gene/annotation manifests and
    output directories. Run proteins after feasibility for the sequence/annotation
    audit.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Assess coverage-only gene-panel feasibility and select populations using shared     callable masks; the proteins stage verifies exact reference translations and     annotation backgrounds.')
    parser.add_argument("--project-dir", required=True, help='Root of the original input project layout; does not select output locations.', metavar="PATH")
    parser.add_argument("--catalog-run-dir", required=True, help='Global catalog run directory containing catalog, reference and matrix subfolders.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--annotation-dir", required=True, help='Annotation dir with the original workflow files.', metavar="PATH")
    parser.add_argument("stage", choices=["feasibility", "proteins"], help="Run feasibility checks or protein preparation.")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.


# Paths are supplied by this script's command-line arguments.
# This preparation computes eligibility, shared callable masks and selection inputs for the final gene analysis.

import os

for name in [
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
]:
    os.environ[name] = "1"
import argparse
import csv
import json
import hashlib
import time
import re
import sys
import fcntl
import gzip
import platform
import traceback
import shutil
from pathlib import Path
from datetime import datetime, timezone
from collections import defaultdict, Counter
import numpy as np
import h5py
import pysam
from Bio.Seq import Seq
from Bio.Data import CodonTable

BASE = _hg_Path(_cli.project_dir)
G = _hg_Path(_cli.catalog_run_dir)
V = G / "instrain_results_coverage_v2"
RUN = _hg_Path(_cli.output_dir)
SOURCE = Path(__file__).resolve().parent / "05_prepare_gene_cohort.py"
LATEST = _hg_Path(_cli.annotation_dir)
POLICY = dict(
    min_samples=5,
    min_sites=3,
    min_genes=200,
    min_coverage=5,
    mask_fraction_numerator=4,
    mask_fraction_denominator=5,
    max_cpus=8,
    selection_independent_of_gene_pi=True,
)


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(8 << 20), b""):
            h.update(b)
    return h.hexdigest()


def digest(x):
    return hashlib.sha256(
        json.dumps(x, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def out(name):
    p = RUN / name
    if not p.resolve().is_relative_to(RUN):
        raise ValueError("Output escapes run")
    for q in [p, *p.parents]:
        if q == RUN.parent:
            break
        if q.is_symlink():
            raise ValueError("Symlink output")
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def atomic(name, data):
    p = out(name)
    t = out(name + ".tmp")
    t.write_text(data)
    t.replace(p)


def js(name, obj):
    atomic(name, json.dumps(obj, indent=2, sort_keys=True) + "\n")


def read(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(name, rows, fields=None):
    rows = list(rows)
    fields = fields or list(rows[0])
    p = out(name)
    t = out(name + ".tmp")
    op = gzip.open if name.endswith(".gz") else open
    with op(t, "wt") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    t.replace(p)


def record(p, full=True):
    p = Path(p)
    s = p.stat()
    return dict(
        path=str(p),
        bytes=s.st_size,
        mtime_ns=s.st_mtime_ns,
        sha256=sha(p) if full else "",
        hash_status="full" if full else "not_consumed_file_metadata_only",
    )


def events(stage, state, **kw):
    js("status.json", dict(time=now(), pid=os.getpid(), stage=stage, state=state, **kw))
    print(now(), stage, state, json.dumps(kw), flush=True)


def pass_fraction(n, L):
    return 5 * n >= 4 * L


def candidate_order(row):
    from fractions import Fraction

    return (
        -row["n_eligible_sites"],
        -Fraction(row["score_numerator"], row["score_denominator"]),
        -row["n_eligible_samples"],
        row["species_id"],
    )


def add_bins(h, entries, L):
    cov = np.zeros(L, dtype=np.int64)
    for mm, key in sorted(entries):
        d = h[key][:]
        if d.ndim != 2 or d.shape[0] != 2:
            raise ValueError("Unexpected coverage shape " + key)
        values = d[0]
        rawpos = d[1]
        pos = rawpos.astype(np.int64)
        if (
            not np.array_equal(pos, rawpos)
            or len(np.unique(pos)) != len(pos)
            or np.any(pos < 0)
            or np.any(pos >= L)
        ):
            raise ValueError("Invalid positions " + key)
        if (
            np.any(~np.isfinite(values))
            or np.any(values < 0)
            or np.any(values != values.astype(np.int64))
        ):
            raise ValueError("Invalid coverage " + key)
        cov[pos] += values.astype(np.int64)
    return cov


def save_masks(name, masks):
    p = out(name)
    t = out(name + ".tmp")
    with t.open("wb") as f:
        np.savez_compressed(f, **masks)
    t.replace(p)


def partial_translation(dna, g):
    partial = g["partial_status"]
    strand = g["strand"]
    code = int(g["translation_table"])
    if partial not in {"00", "01", "10", "11"}:
        raise ValueError("Unknown partial flag")
    s = str(Seq(dna[: len(dna) // 3 * 3]).translate(table=code))
    start_partial = partial[0 if strand == "+" else 1] == "1"
    if not start_partial:
        if (
            g["start_type"] not in CodonTable.unambiguous_dna_by_id[code].start_codons
            or dna[:3] != g["start_type"]
        ):
            raise ValueError("Inconsistent start metadata")
        s = "M" + s[1:]
    elif g["start_type"] != "Edge":
        raise ValueError("Partial start must be Edge")
    return s[:-1] if s.endswith("*") else s


def feasibility():
    if (RUN / "selection_manifest.json").exists():
        frozen = json.loads((RUN / "selection_manifest.json").read_text())
        assert frozen["code_sha256"] == sha(SOURCE), "Frozen selection code changed"
        for name, key in [
            ("config.json", "config_sha256"),
            ("selected_species.tsv", "selected_sha256"),
            ("species_selection_audit.tsv", "audit_sha256"),
            ("selected_matched_genes.tsv", "matched_sha256"),
        ]:
            assert sha(RUN / name) == frozen[key], "Frozen selection artifact changed"
        for sid, value in frozen["shared_mask_sha256"].items():
            assert sha(RUN / ("masks/" + sid + "_shared.npz")) == value
        return frozen
    started = time.time()
    events("preflight", "RUNNING")
    paths = dict(
        metadata=G / "inputs/samples.tsv",
        taxonomy=G / "03_catalog/species_cluster_gtdb_taxonomy.tsv",
        populations=V / "population_reporting_audit/population_metrics.tsv",
        reference=G / "instrain_reference/combined_375_representatives.fasta",
        gff=G / "instrain_reference/combined_375_genes.gff",
        stb=G / "instrain_reference/representative_MAGs.stb",
        provenance=V / "03_qc/profile_provenance.json",
        benchmark=V
        / "stop_gene_analysis/SPC0228_gene_pi_audit_20261023/shared_callable_regions.tsv",
    )
    inventory = [record(p) for p in paths.values()]
    meta = read(paths["metadata"])
    taxonomy = read(paths["taxonomy"])
    population = read(paths["populations"])
    assert (
        len(meta) == 37
        and len({x["sample_id"] for x in meta}) == 37
        and len({x["site"] for x in meta}) == 8
    )
    assert (
        len(taxonomy) == 375 and len({x["species_cluster_id"] for x in taxonomy}) == 375
    )
    assert (
        len(population) == 37 * 375
        and len({(x["sample"], x["cluster"]) for x in population}) == 37 * 375
    )
    md = {x["sample_id"]: x for x in meta}
    tax = {x["species_cluster_id"]: x for x in taxonomy}
    den = Counter(x["site"] for x in meta)
    prov = json.loads(paths["provenance"].read_text())
    assert (
        next(x["sha256"] for x in inventory if x["path"] == str(paths["reference"]))
        == prov["fasta_sha256"]
    )
    assert (
        next(x["sha256"] for x in inventory if x["path"] == str(paths["stb"]))
        == prov["stb_sha256"]
    )
    eligible = defaultdict(list)
    eligibility = []
    for p in population:
        s = p["sample"]
        sid = p["cluster"]
        assert p["site"] == md[s]["site"] and float(p["depth_ft"]) == float(
            md[s]["depth_ft"]
        )
        try:
            b = float(p["breadth_minCov"])
            pi = float(p["nucleotide_diversity"])
            good = (
                np.isfinite(b)
                and b >= 0.6
                and np.isfinite(pi)
                and 0 <= pi <= 0.75 + 2e-7
            )
        except ValueError:
            good = False
        assert good == (p["passes_pi_analysis"] == "1")
        if good:
            eligible[sid].append(s)
        eligibility.append(
            dict(
                species_id=sid,
                sample=s,
                site=p["site"],
                depth_ft=p["depth_ft"],
                taxonomy=tax[sid]["classification"],
                eligible=bool(good),
                breadth_minCov=p["breadth_minCov"],
                native_genome_pi=p["nucleotide_diversity"],
                reason=p["missing_or_exclusion_reason"],
            )
        )
    table("species_sample_eligibility.tsv", eligibility)
    candidates = [
        sid
        for sid in sorted(tax)
        if tax[sid]["classification"].startswith("d__Bacteria;")
        and len(eligible[sid]) >= 5
        and len({md[s]["site"] for s in eligible[sid]}) >= 3
    ]
    assert (
        len(candidates) == 19
    ), "Candidate availability changed; investigate before using frozen expected audit"
    config = dict(
        contract="HZ_GENE_READINESS_AUDIT_V1",
        scope="Resolve panel feasibility and annotation background; does not execute gene-pi ranking analysis",
        policy=POLICY,
        candidates=candidates,
        inputs=inventory,
        python=sys.version,
        platform=platform.platform(),
        code_sha256=sha(SOURCE),
    )
    cfg_hash = digest(config)
    config["fingerprint"] = cfg_hash
    if (RUN / "config.json").exists():
        assert (
            json.loads((RUN / "config.json").read_text())["fingerprint"] == cfg_hash
        ), "Source/config changed; new run needed"
    else:
        js("config.json", config)
    lengths = {}
    for l in Path(str(paths["reference"]) + ".fai").read_text().splitlines():
        x = l.split("\t")
        if x[0].split("~")[0] in candidates:
            lengths[x[0]] = int(x[1])
    genes = []
    model = None
    seqhdr = None
    with paths["gff"].open() as f:
        for line in f:
            if line.startswith("# Sequence Data:"):
                seqhdr = re.search(r'seqhdr="([^"]+)"', line)[1]
                model = None
            elif line.startswith("# Model Data:"):
                model = line.strip()
            elif not line.startswith("#"):
                x = line.rstrip().split("\t")
                if len(x) != 9 or x[2] != "CDS" or x[0] not in lengths:
                    continue
                a = dict(y.split("=", 1) for y in x[8].split(";") if "=" in y)
                sid = x[0].split("~")[0]
                codes = set([a["transl_table"]] if "transl_table" in a else [])
                if model and seqhdr == x[0]:
                    codes.update(re.findall(r"transl_table=(\d+)", model))
                assert len(codes) == 1 and 1 <= int(x[3]) <= int(x[4]) <= lengths[x[0]]
                genes.append(
                    dict(
                        species_id=sid,
                        scaffold=x[0],
                        gene=a["ID"],
                        gene_key=json.dumps(
                            [sid, x[0], a["ID"]], separators=(",", ":")
                        ),
                        start_1based=int(x[3]),
                        end_1based=int(x[4]),
                        gene_length=int(x[4]) - int(x[3]) + 1,
                        strand=x[6],
                        phase=int(x[7]),
                        partial_status=a.get("partial", "unknown"),
                        translation_table=int(next(iter(codes))),
                        start_type=a.get("start_type", ""),
                        genetic_code_source=model,
                    )
                )
    assert len({g["gene_key"] for g in genes}) == len(genes)
    table("candidate_reference_genes.tsv", genes)
    # Process one sample at a time; only coverage values are inspected. clonT is checked structurally.
    sample_species = {
        s: [sid for sid in candidates if s in eligible[sid]]
        for s in sorted({s for sid in candidates for s in eligible[sid]})
    }
    stamps = []
    for ordinal, (s, sids) in enumerate(sample_species.items(), 1):
        p = V / "01_profiles" / ("coverm-genome." + s + "_forward_paired.fq.gz.IS")
        cp = out("checkpoints/" + s + ".json")
        npz = out("masks/" + s + ".npz")
        attrs = {x["name"]: x["value"] for x in read(p / "raw_data/attributes.tsv")}
        assert (
            attrs["version"] == "1.3.9"
            and Path(attrs["fasta_loc"]) == paths["reference"]
        )
        log = p / "log/log.log"
        with log.open() as f:
            prefix = f.read(16000)
        commands = [
            x for x in prefix.splitlines() if "Command to run inStrain was:" in x
        ]
        assert len(commands) == 1
        for k, value in [
            ("min_cov", "5"),
            ("min_read_ani", "0.95"),
            ("min_freq", "0.05"),
            ("fdr", "1e-6"),
        ]:
            assert re.search(
                r"--" + k + r"\s+" + re.escape(value) + r"(?:\s|$)", commands[0]
            )
        covpath = p / "raw_data/covT.hd5"
        clonpath = p / "raw_data/clonT.hd5"
        sources = [record(covpath, False), record(clonpath, False)]
        signature = digest(
            dict(config=cfg_hash, sample=s, species=sids, sources=sources)
        )
        if cp.exists():
            previous = json.loads(cp.read_text())
            if previous["signature"] != signature or previous["mask_sha256"] != sha(
                npz
            ):
                raise ValueError("Stale cache checkpoint " + s)
            inventory.extend(previous["inputs"])
            events(
                "coverage",
                "RUNNING",
                sample=s,
                ordinal=ordinal,
                total=len(sample_species),
                resume=True,
            )
            continue
        events(
            "coverage",
            "RUNNING",
            sample=s,
            ordinal=ordinal,
            total=len(sample_species),
            species=sids,
        )
        t0 = time.time()
        wanted = {sc for sc in lengths if sc.split("~")[0] in sids}
        coverage_keys = defaultdict(list)
        clonality_scaffolds = set()
        with h5py.File(covpath, "r") as fc, h5py.File(clonpath, "r") as fl:
            for name in fc.keys():
                sc, mm = name.rsplit("::", 1)
                if sc in wanted:
                    coverage_keys[sc].append((int(mm), name))
            for name in fl.keys():
                sc, mm = name.rsplit("::", 1)
                if sc in wanted:
                    assert fl[name].ndim == 2 and fl[name].shape[0] == 2
                    clonality_scaffolds.add(sc)
            arrays = {}
            stats = defaultdict(lambda: dict(bases=0, sum_coverage=0, callable_bases=0))
            for sc in sorted(wanted):
                L = lengths[sc]
                cov = add_bins(fc, coverage_keys[sc], L)
                m5 = cov >= 5
                m10 = cov >= 10
                if m5.any() and sc not in clonality_scaffolds:
                    raise ValueError(
                        "Missing compatible clonality for callable scaffold " + sc
                    )
                arrays[sc + "__5"] = np.packbits(m5)
                arrays[sc + "__10"] = np.packbits(m10)
                st = stats[sc.split("~")[0]]
                st["bases"] += L
                st["sum_coverage"] += int(cov.sum())
                st["callable_bases"] += int(m5.sum())
        by_pop = {(x["sample"], x["cluster"]): x for x in population}
        for sid, st in stats.items():
            actual = by_pop[s, sid]
            assert int(actual["reference_length_bp"]) == st["bases"]
            assert (
                abs(st["sum_coverage"] / st["bases"] - float(actual["coverage_mean"]))
                < 1e-7
            ), (s, sid, "coverage")
            assert (
                abs(
                    st["callable_bases"] / st["bases"] - float(actual["breadth_minCov"])
                )
                < 1e-9
            ), (s, sid, "breadth")
        # Hash each consumed coverage cache, preserve clonality as unconsumed/structural only.
        fullcov = record(covpath, True)
        clonrec = record(clonpath, False)
        clonrec["hash_status"] = "header_and_dataset_schema_checked_no_pi_values_read"
        assert (fullcov["bytes"], fullcov["mtime_ns"]) == (
            sources[0]["bytes"],
            sources[0]["mtime_ns"],
        )
        assert (clonrec["bytes"], clonrec["mtime_ns"]) == (
            sources[1]["bytes"],
            sources[1]["mtime_ns"],
        )
        inputs = [fullcov, clonrec, record(log), record(p / "raw_data/attributes.tsv")]
        save_masks(str(npz.relative_to(RUN)), arrays)
        js(
            str(cp.relative_to(RUN)),
            dict(
                signature=signature,
                inputs=inputs,
                mask_sha256=sha(npz),
                populations=stats,
                seconds=time.time() - t0,
                completed=now(),
            ),
        )
        inventory.extend(inputs)
    # Frozen selection depends only on coverage masks, availability and metadata.
    events("selection", "RUNNING")
    matched = []
    audit = []
    common_files = {}
    gene_by_sid = defaultdict(list)
    for g in genes:
        gene_by_sid[g["species_id"]].append(g)
    for sid in candidates:
        common = {
            sc: np.ones(L, dtype=bool)
            for sc, L in lengths.items()
            if sc.startswith(sid + "~")
        }
        common10 = {sc: np.ones(len(m), dtype=bool) for sc, m in common.items()}
        for s in eligible[sid]:
            with np.load(RUN / ("masks/" + s + ".npz")) as cache:
                for sc in common:
                    L = lengths[sc]
                    common[sc] &= np.unpackbits(cache[sc + "__5"])[:L].astype(bool)
                    common10[sc] &= np.unpackbits(cache[sc + "__10"])[:L].astype(bool)
        save_masks(
            "masks/" + sid + "_shared.npz",
            {sc + "__5": np.packbits(m) for sc, m in common.items()}
            | {sc + "__10": np.packbits(m) for sc, m in common10.items()},
        )
        common_files[sid] = sha(RUN / ("masks/" + sid + "_shared.npz"))
        n5 = n10 = 0
        for g in gene_by_sid[sid]:
            lo = g["start_1based"] - 1
            hi = g["end_1based"]
            pos = np.flatnonzero(common[g["scaffold"]][lo:hi]) + lo + 1
            p10 = np.flatnonzero(common10[g["scaffold"]][lo:hi]) + lo + 1
            n = len(pos)
            nt = len(p10)
            ok = pass_fraction(n, g["gene_length"])
            ok10 = pass_fraction(nt, g["gene_length"])
            n5 += ok
            n10 += ok10
            matched.append(
                dict(
                    **g,
                    matched_base_count=n,
                    matched_fraction=n / g["gene_length"],
                    mask_sha256=hashlib.sha256(
                        np.asarray(pos, dtype="<u8").tobytes()
                    ).hexdigest(),
                    retained=ok,
                    ten_coverage_base_count=nt,
                    ten_coverage_retained=ok10
                )
            )
        # Integer eligibility fractions are ordered exactly by a common denominator.
        from fractions import Fraction

        site_counts = Counter(md[s]["site"] for s in eligible[sid])
        score = sum(
            (Fraction(site_counts[site], den[site]) for site in sorted(den)), Fraction()
        ) / len(den)
        audit.append(
            dict(
                species_id=sid,
                n_eligible_samples=len(eligible[sid]),
                n_eligible_sites=len(site_counts),
                n_matched_genes=n5,
                n_matched_genes_10x=n10,
                score=float(score),
                score_numerator=score.numerator,
                score_denominator=score.denominator,
                taxonomy=tax[sid]["classification"],
                eligible_samples=";".join(sorted(eligible[sid])),
                site_numerators=json.dumps(dict(site_counts), sort_keys=True),
                site_denominators=json.dumps(dict(den), sort_keys=True),
                cache_status="available_and_coverage_validated",
                feasible=n5 >= 200,
                selection_rank="",
                selected=False,
                reason="fewer_than_200_shared_genes" if n5 < 200 else "feasible",
            )
        )
    from fractions import Fraction

    feasible = sorted([x for x in audit if x["feasible"]], key=candidate_order)
    for rank, x in enumerate(feasible, 1):
        x.update(
            selection_rank=rank,
            selected=rank <= 10,
            reason="selected" if rank <= 10 else "feasible_outside_top_ten",
        )
    selected = feasible[:10]
    selected_ids = {x["species_id"] for x in selected}
    for sid in tax:
        if sid in candidates:
            continue
        ss = eligible[sid]
        sc = Counter(md[s]["site"] for s in ss)
        row = dict.fromkeys(audit[0], "")
        row.update(
            species_id=sid,
            n_eligible_samples=len(ss),
            n_eligible_sites=len(sc),
            taxonomy=tax[sid]["classification"],
            feasible=False,
            selected=False,
            reason=(
                "not_verified_bacterial_taxonomy"
                if not tax[sid]["classification"].startswith("d__Bacteria;")
                else "insufficient_samples_or_sites"
            ),
            site_numerators=json.dumps(dict(sc), sort_keys=True),
            site_denominators=json.dumps(dict(den), sort_keys=True),
            cache_status="not_required_for_rejected_candidate",
        )
        audit.append(row)
    table("species_selection_audit.tsv", sorted(audit, key=lambda x: x["species_id"]))
    table("selected_species.tsv", selected)
    table("candidate_matched_genes.tsv", matched)
    table(
        "selected_matched_genes.tsv",
        [g for g in matched if g["species_id"] in selected_ids and g["retained"]],
    )
    benchmark = read(paths["benchmark"])
    ours = {g["gene_key"]: g for g in matched if g["species_id"] == "SPC0228"}
    for b in benchmark:
        k = json.dumps(b["gene_id"].split("|"), separators=(",", ":"))
        g = ours[k]
        assert g["matched_base_count"] == int(b["all12_common_callable_bases"])
        assert g["retained"] == (b["all12_common_mask_eligible"] == "True")
    assert (
        sum(g["retained"] for g in ours.values()) == 1502
        and len(eligible["SPC0228"]) == 12
    )
    # Selection frozen before any annotation/protein input is read.
    selection = dict(
        contract="HZ_GENE_READINESS_AUDIT_V1",
        selection_frozen=now(),
        config_sha256=sha(RUN / "config.json"),
        audit_sha256=sha(RUN / "species_selection_audit.tsv"),
        selected_sha256=sha(RUN / "selected_species.tsv"),
        matched_sha256=sha(RUN / "selected_matched_genes.tsv"),
        shared_mask_sha256=common_files,
        selected_species=[x["species_id"] for x in selected],
        n_candidates=len(candidates),
        feasible_candidates=len(feasible),
        SPC0228_matched_genes=1502,
        SPC0228_eligible_samples=12,
        SPC0228_selection_rank=next(
            x["selection_rank"] for x in feasible if x["species_id"] == "SPC0228"
        ),
        benchmark_all_genes_agree=True,
        code_sha256=sha(SOURCE),
        seconds=time.time() - started,
        diversity_values_read=False,
    )
    js("selection_manifest.json", selection)
    table("input_manifest.tsv", inventory)
    events(
        "selection",
        "COMPLETED",
        selected=selection["selected_species"],
        feasible=len(feasible),
    )
    return selection


def proteins():
    selection = json.loads((RUN / "selection_manifest.json").read_text())
    assert (
        sha(RUN / "selected_species.tsv") == selection["selected_sha256"]
        and sha(RUN / "selected_matched_genes.tsv") == selection["matched_sha256"]
    )
    genes = read(RUN / "selected_matched_genes.tsv")
    manifest = []
    sequences = []
    with pysam.FastaFile(
        str(G / "instrain_reference/combined_375_representatives.fasta")
    ) as fa:
        for i, g in enumerate(
            sorted(genes, key=lambda x: (x["species_id"], x["scaffold"], x["gene"])), 1
        ):
            dna = fa.fetch(
                g["scaffold"], int(g["start_1based"]) - 1, int(g["end_1based"])
            )
            if g["strand"] == "-":
                dna = str(Seq(dna).reverse_complement())
            dna = dna[int(g["phase"]) :]
            s = partial_translation(dna, g)
            flags = []
            if not s or "*" in s or set(s) - set("ACDEFGHIKLMNPQRSTVWYBXZJUO"):
                flags.append("invalid_query_sequence")
            q = "BG%06d" % i
            manifest.append(
                dict(
                    query_id=q,
                    gene_key=g["gene_key"],
                    species_id=g["species_id"],
                    scaffold=g["scaffold"],
                    gene=g["gene"],
                    protein_length=len(s),
                    sequence_sha256=hashlib.sha256(s.encode()).hexdigest(),
                    partial_status=g["partial_status"],
                    translation_table=g["translation_table"],
                    start_type=g["start_type"],
                    search_readiness="BLOCKED" if flags else "READY",
                    reason=";".join(flags),
                    query_source="original_reference_GFF_CDS_strand_aware_translation",
                )
            )
            if not flags:
                sequences.append(">" + q + "\n" + s + "\n")
    table("gene_manifest.tsv", manifest)
    atomic("proteins.faa", "".join(sequences))
    events(
        "proteins",
        "COMPLETED",
        queries=len(sequences),
        blocked=sum(x["search_readiness"] == "BLOCKED" for x in manifest),
    )
    return manifest


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "stage",
        choices=["feasibility", "proteins"],
        help="Run coverage feasibility or the subsequent protein/annotation audit.",
    )
    args = _cli
    with out("driver.lock").open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            if args.stage == "feasibility":
                feasibility()
                proteins()
            else:
                proteins()
        except BaseException:
            events(args.stage, "FAILED", error=traceback.format_exc())
            raise


if __name__ == "__main__":
    main()
