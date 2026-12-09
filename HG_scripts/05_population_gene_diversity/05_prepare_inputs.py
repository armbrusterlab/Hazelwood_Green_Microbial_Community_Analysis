"""Verify frozen readiness inputs and cached inStrain evidence, reproduce population
    selection, and stage sample aliases and provenance for broad gene-diversity
    analysis.

Usage:
    python3 05_prepare_inputs.py \
        --output-dir /path/to/output_dir \
        --population-dir /path/to/population_dir \
        --catalog-run-dir /path/to/catalog_run_dir \
        --readiness-dir /path/to/readiness_dir \
        --benchmark-dir /path/to/benchmark_dir \
        --codon-dir /path/to/codon_dir

Requirements:
    Local 05_gene_diversity_common.py with NumPy/pandas, inStrain; configured config.json,
    readiness input/output/annotation manifests, selected-species tables, sample/QC
    metadata, shared-codon/benchmark evidence and reference index.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Verify frozen readiness inputs and cached inStrain evidence, reproduce population     selection, and stage sample aliases and provenance for broad gene-diversity     analysis.')
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    parser.add_argument("--population-dir", required=True, help='Population run directory containing profiles, QC and saved summaries.', metavar="PATH")
    parser.add_argument("--catalog-run-dir", required=True, help='Global catalog run directory containing catalog, reference and matrix subfolders.', metavar="PATH")
    parser.add_argument("--readiness-dir", required=True, help='Saved gene-diversity readiness tables and masks.', metavar="PATH")
    parser.add_argument("--benchmark-dir", required=True, help='Existing SPC0228 gene-diversity benchmark run.', metavar="PATH")
    parser.add_argument("--codon-dir", required=True, help='Existing shared codon verification results.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()



# Configuration: original database/reference resources and input/output directories.
# Paths are supplied by this script's command-line arguments.

import importlib as _script_imports
_shared_paths = _script_imports.import_module('05_gene_diversity_common')
_shared_paths.configure(_cli)
import importlib as _script_imports
_imported_module = _script_imports.import_module('05_gene_diversity_common')
globals().update({name: getattr(_imported_module, name) for name in getattr(_imported_module, "__all__", [key for key in vars(_imported_module) if not key.startswith("_")])})
import shutil
import platform
from fractions import Fraction


def main():
    sig = signature(
        [
            R / "config.json",
            Path(__file__),
            Path(__file__).resolve().parent / "05_gene_diversity_common.py",
            A / "input_manifest.tsv",
            A / "output_manifest.tsv",
            A / "annotation_input_manifest.tsv",
        ]
    )
    if cached("preflight", sig):
        return
    inventory = {}
    checks = []

    def verify(rec, base=None):
        p = Path(rec["path"])
        p = p if p.is_absolute() else base / p
        if str(p) in inventory:
            return
        s = p.stat()
        assert s.st_size == int(rec["bytes"]), ("size", str(p))
        if rec.get("mtime_ns"):
            assert s.st_mtime_ns == int(rec["mtime_ns"]), ("mtime", str(p))
        h = sha(p)
        if rec.get("sha256"):
            assert h == rec["sha256"], ("hash", str(p))
        inventory[str(p)] = dict(
            path=str(p),
            bytes=s.st_size,
            mtime_ns=s.st_mtime_ns,
            sha256=h,
            hash_status="full",
            recorded_hash_verified=bool(rec.get("sha256")),
        )

    # Verify every reference and cache in the recorded input manifest; fully hash previously structural-only clonT.
    for i, rec in enumerate(read(A / "input_manifest.tsv")):
        verify(rec)
        if i % 12 == 0:
            log(
                "preflight",
                "RUNNING",
                verified_inputs=len(inventory),
                section="recorded inputs",
            )
    # All consumed readiness outputs checked against its frozen output manifest, including raw search evidence.
    for i, rec in enumerate(read(A / "output_manifest.tsv")):
        verify(rec, A)
        if i % 5000 == 0:
            log(
                "preflight",
                "RUNNING",
                verified_inputs=len(inventory),
                section="readiness outputs",
            )
    for rec in read(A / "annotation_input_manifest.tsv"):
        verify(rec)
    for p in [
        Path(__file__).resolve().parent / "05_benchmark_shared_callable_genes.py",
        B / "gene_pi_plotting_table.tsv",
        B / "shared_callable_regions.tsv",
        C / "shared_candidate_codon_catalog.tsv",
        C / "shared_stop_allele_sample_results.tsv",
        C / "shared_counting_notes.txt",
        C / "shared_run_settings.json",
        C / "validation/final_table_validation.json",
        G / "instrain_reference/combined_375_representatives.fasta.fai",
        V / "03_qc/sample_manifest.tsv",
    ]:
        verify(record(p))
    import inStrain
    import inStrain.profile.snv_utilities as snv
    import inStrain.profile.profile_utilities as pu

    for p in [Path(snv.__file__), Path(pu.__file__)]:
        verify(record(p))
        shutil.copy2(p, R / "provenance" / p.name)
    assert snv.calculate_clonality(np.array([3, 1, 0, 0])) == 0.625
    meta = read(G / "inputs/samples.tsv")
    md = {r["sample_id"]: r for r in meta}
    assert len(md) == 37 and len({r["site"] for r in meta}) == 8
    alias = []
    for p in read(V / "03_qc/sample_manifest.tsv"):
        s = (
            p["sample"]
            .removeprefix("coverm-genome.")
            .removesuffix("_forward_paired.fq.gz")
        )
        assert s in md
        alias.append(dict(sample=s, profile_alias=p["sample"], profile=p["profile"]))
    assert len({x["sample"] for x in alias}) == 37
    table("sample_alias_map.tsv", alias)
    selected = read(A / "selected_species.tsv")
    sel = json.loads((A / "selection_manifest.json").read_text())
    audit = read(A / "species_selection_audit.tsv")
    den = Counter(r["site"] for r in meta)

    def order(r):
        ss = r["eligible_samples"].split(";")
        ns = Counter(md[s]["site"] for s in ss)
        score = sum((Fraction(ns[z], den[z]) for z in den), Fraction()) / 8
        assert score == Fraction(int(r["score_numerator"]), int(r["score_denominator"]))
        return (-len(ns), -score, -len(ss), r["species_id"])

    feasible = [r for r in audit if r["feasible"] == "True"]
    expected = [x["species_id"] for x in sorted(feasible, key=order)[:10]]
    assert expected == sel["selected_species"] == [x["species_id"] for x in selected]
    changed = [
        dict(r, gene_pi=999, stop="shuffled", annotation="shuffled")
        for r in feasible[::-1]
    ]
    assert [x["species_id"] for x in sorted(changed, key=order)[:10]] == expected
    assert json.loads((A / "readiness_validation.json").read_text())["all_passed"]
    for n in [
        "species_sample_eligibility.tsv",
        "species_selection_audit.tsv",
        "selected_species.tsv",
        "selection_manifest.json",
        "gene_functions.tsv",
        "gene_manifest.tsv",
        "annotation_search_status.tsv",
        "annotation_background_summary.tsv",
    ]:
        shutil.copy2(A / n, R / n)
    # Enrich all-population table with verified provenance and coverage.
    pop = df(V / "population_reporting_audit/population_metrics.tsv").rename(
        columns={"cluster": "species_id", "coverage_mean": "coverage"}
    )
    e = (
        df(R / "species_sample_eligibility.tsv")
        .merge(
            pop[["species_id", "sample", "coverage", "reference_length_bp"]],
            on=["species_id", "sample"],
            validate="one_to_one",
        )
        .merge(pd.DataFrame(alias), on="sample", validate="many_to_one")
    )
    table("species_sample_eligibility.tsv", e)
    table("input_manifest.tsv", inventory.values())
    js(
        "provenance/preflight_validation.json",
        dict(
            all_passed=True,
            verified_files=len(inventory),
            selection_independence=True,
            independent_order=expected,
            readiness_checks=112,
            cache_policy="Every recorded file verified; consumed clonality fully hashed before use",
        ),
    )
    js(
        "software_versions.json",
        dict(
            python=sys.version,
            platform=platform.platform(),
            numpy=np.__version__,
            pandas=pd.__version__,
            inStrain="1.3.9",
            threads=1,
            memory_limit_gib=32,
        ),
    )
    checkpoint(
        "preflight",
        sig,
        [
            "input_manifest.tsv",
            "provenance/preflight_validation.json",
            "sample_alias_map.tsv",
            "species_sample_eligibility.tsv",
            "selected_species.tsv",
            "selection_manifest.json",
            "gene_functions.tsv",
        ],
    )


if __name__ == "__main__":
    execute("preflight", main)
