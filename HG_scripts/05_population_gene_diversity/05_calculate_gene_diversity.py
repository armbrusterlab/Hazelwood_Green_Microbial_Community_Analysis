"""Reconstruct saved inStrain coverage/clonality arrays and calculate gene pi on fixed
    shared-callable positions, writing matched and sensitivity tables and benchmark
    checks.

Usage:
    python3 05_calculate_gene_diversity.py \
        --output-dir /path/to/output_dir \
        --population-dir /path/to/population_dir \
        --catalog-run-dir /path/to/catalog_run_dir \
        --readiness-dir /path/to/readiness_dir \
        --benchmark-dir /path/to/benchmark_dir \
        --codon-dir /path/to/codon_dir

Requirements:
    Local 05_gene_diversity_common.py with NumPy/pandas, h5py; frozen input
    inventory/configuration, coverage/clonality HDF5 caches, shared-mask NPZs, candidate
    gene coordinates, sample metadata, and prior benchmark outputs.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Reconstruct saved inStrain coverage/clonality arrays and calculate gene pi on fixed     shared-callable positions, writing matched and sensitivity tables and benchmark     checks.')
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
import h5py
import math


def reconstruct(h, entries, L, kind):
    arr = np.zeros(L, dtype=np.int64) if kind == "coverage" else np.full(L, np.nan)
    for mm, key in sorted(entries):
        d = h[key][:]
        assert d.ndim == 2 and d.shape[0] == 2
        values = d[0]
        raw = d[1]
        pos = raw.astype(np.int64)
        assert (
            np.array_equal(raw, pos)
            and len(np.unique(pos)) == len(pos)
            and np.all((pos >= 0) & (pos < L))
        )
        assert np.all(np.isfinite(values))
        if kind == "coverage":
            assert np.all(values >= 0) and np.array_equal(
                values, values.astype(np.int64)
            )
            arr[pos] += values.astype(np.int64)
        else:
            assert np.all((values >= 0.25 - 2e-7) & (values <= 1))
            arr[pos] = values
    return arr


def overlap_flags(genes):
    ans = {g["gene_key"]: False for g in genes}
    scs = defaultdict(list)
    for g in genes:
        scs[g["scaffold"]].append(g)
    for rows in scs.values():
        active = []
        for g in sorted(rows, key=lambda z: int(z["start_1based"])):
            lo = int(g["start_1based"])
            active = [p for p in active if int(p["end_1based"]) >= lo]
            for p in active:
                ans[p["gene_key"]] = ans[g["gene_key"]] = True
            active.append(g)
    return ans


def extract(s, sids, base_sig, inventory, genes, lengths, md, overlap):
    names = {sid: "tables/" + sid + "__" + s + ".tsv.gz" for sid in sids}
    todo = []
    for sid in sids:
        if not cached("calculate_" + sid + "__" + s, base_sig):
            todo.append(sid)
    if not todo:
        return
    log("calculate", "RUNNING", sample=s, species=todo)
    prof = V / "01_profiles" / ("coverm-genome." + s + "_forward_paired.fq.gz.IS")
    covp = prof / "raw_data/covT.hd5"
    clonp = prof / "raw_data/clonT.hd5"
    for p in [covp, clonp]:
        rec = inventory[str(p)]
        st = p.stat()
        assert st.st_size == int(rec["bytes"]) and st.st_mtime_ns == int(
            rec["mtime_ns"]
        )
    masks = {}
    for sid in todo:
        with np.load(A / "masks" / (sid + "_shared.npz")) as f:
            masks[sid] = {
                key: np.unpackbits(f[key])[: lengths[key.rsplit("__", 1)[0]]].astype(
                    bool
                )
                for key in f.files
            }
    bysc = defaultdict(list)
    for g in genes:
        if g["species_id"] in todo:
            bysc[g["scaffold"]].append(g)
    rows = defaultdict(list)
    stats = defaultdict(
        lambda: dict(bases=0, coverage_sum=0, callable_bases=0, pi_sum=0.0)
    )
    spot = []
    with h5py.File(covp, "r") as fc, h5py.File(clonp, "r") as fl:
        keys = []
        for f in [fc, fl]:
            k = defaultdict(list)
            for name in f.keys():
                sc, mm = name.rsplit("::", 1)
                if sc.split("~")[0] in todo:
                    k[sc].append((int(mm), name))
            keys.append(k)
        for sc, L in lengths.items():
            sid = sc.split("~")[0]
            if sid not in todo:
                continue
            cov = reconstruct(fc, keys[0][sc], L, "coverage")
            clon = reconstruct(fl, keys[1][sc], L, "clonality")
            call = cov >= 5
            assert np.array_equal(call, np.isfinite(clon)), (
                s,
                sc,
                "finite/callable mismatch",
            )
            for threshold in [5, 10]:
                assert np.all(
                    ~masks[sid][sc + "__" + str(threshold)] | (cov >= threshold)
                )
            st = stats[sid]
            st["bases"] += L
            st["coverage_sum"] += int(cov.sum())
            st["callable_bases"] += int(call.sum())
            st["pi_sum"] += float(np.sum(1 - clon[call]))
            for g in bysc[sc]:
                lo = int(g["start_1based"]) - 1
                hi = int(g["end_1based"])
                Lgene = hi - lo
                for threshold in (
                    [5, 10]
                    if sid in ["SPC0072", "SPC0349"]
                    and g["ten_coverage_retained"] == "True"
                    else [5]
                ):
                    mask = masks[sid][sc + "__" + str(threshold)][lo:hi]
                    n = int(mask.sum())
                    assert n * 5 >= 4 * Lgene
                    pos = np.flatnonzero(mask) + lo + 1
                    mh = hashlib.sha256(
                        np.asarray(pos, dtype="<u8").tobytes()
                    ).hexdigest()
                    if threshold == 5:
                        assert (
                            n == int(g["matched_base_count"]) and mh == g["mask_sha256"]
                        )
                    else:
                        assert n == int(g["ten_coverage_base_count"])
                    vals = 1 - clon[lo:hi][mask]
                    assert len(vals) == n and np.all(np.isfinite(vals))
                    # Invariant positions remain in the fixed shared-mask denominator.
                    pi = float(vals.mean())
                    assert -2e-7 <= pi <= 0.75 + 2e-7
                    rows[sid].append(
                        dict(
                            species_id=sid,
                            scaffold=sc,
                            gene=g["gene"],
                            gene_key=g["gene_key"],
                            sample=s,
                            site=md[s]["site"],
                            depth_ft=float(md[s]["depth_ft"]),
                            gene_length=Lgene,
                            start_1based=lo + 1,
                            end_1based=hi,
                            strand=g["strand"],
                            phase=g["phase"],
                            retained_bases=n,
                            retained_fraction=n / Lgene,
                            mask_sha256=mh,
                            pi=pi,
                            matched_mean_coverage=float(cov[lo:hi][mask].mean()),
                            partial_status=g["partial_status"],
                            overlap=overlap[g["gene_key"]],
                            short_retained_sequence=n < 150,
                            min_coverage=threshold,
                        )
                    )
            # Independent scalar reconstruction for source spot checks (three per species/sample, plus an invariant gene when found).
            candidates = [g for g in bysc[sc] if g["retained"] == "True"]
            existing = [z for z in spot if z["species_id"] == sid]
            if candidates and (
                len(existing) < 3 or not any(z["pi"] == 0 for z in existing)
            ):
                g = candidates[0]
                lo = int(g["start_1based"]) - 1
                hi = int(g["end_1based"])
                mask = masks[sid][sc + "__5"][lo:hi]
                positions = set((np.flatnonzero(mask) + lo).tolist())
                direct = {}
                for mm, key in sorted(keys[1][sc]):
                    d = fl[key][:]
                    for value, p in zip(d[0], d[1]):
                        p = int(p)
                        if p in positions:
                            direct[p] = float(value)
                assert len(direct) == len(positions)
                independent = math.fsum(1 - direct[p] for p in sorted(positions)) / len(
                    positions
                )
                actual = next(
                    r["pi"]
                    for r in rows[sid]
                    if r["gene_key"] == g["gene_key"] and r["min_coverage"] == 5
                )
                assert abs(independent - actual) < 1e-12
                spot.append(
                    dict(
                        species_id=sid,
                        sample=s,
                        gene_key=g["gene_key"],
                        source_positions=len(positions),
                        pi=actual,
                        independent_pi=independent,
                        absolute_difference=abs(independent - actual),
                    )
                )
    pop = {
        (r["cluster"], r["sample"]): r
        for r in read(V / "population_reporting_audit/population_metrics.tsv")
    }
    recon = []
    for sid in todo:
        st = stats[sid]
        p = pop[sid, s]
        bg = st["coverage_sum"] / st["bases"]
        native = st["pi_sum"] / st["callable_bases"]
        assert (
            abs(bg - float(p["coverage_mean"])) < 1e-7
            and abs(st["callable_bases"] / st["bases"] - float(p["breadth_minCov"]))
            < 1e-9
        )
        assert abs(native - float(p["nucleotide_diversity"])) < 2e-7, (
            s,
            sid,
            native,
            p["nucleotide_diversity"],
        )
        for r in rows[sid]:
            r.update(
                species_background_coverage=bg,
                relative_coverage=r["matched_mean_coverage"] / bg,
            )
        recon.append(
            dict(
                species_id=sid,
                sample=s,
                reconstructed_pi=native,
                reported_pi=float(p["nucleotide_diversity"]),
                pi_absolute_difference=abs(native - float(p["nucleotide_diversity"])),
                coverage=bg,
                callable_bases=st["callable_bases"],
                reference_bases=st["bases"],
            )
        )
        table(names[sid], rows[sid])
        diag = "diagnostics/" + sid + "__" + s + ".json"
        js(
            diag,
            dict(
                reconstruction=recon[-1],
                spot_checks=[x for x in spot if x["species_id"] == sid],
            ),
        )
        checkpoint("calculate_" + sid + "__" + s, base_sig, [names[sid], diag])
    for p in [covp, clonp]:
        st = p.stat()
        rec = inventory[str(p)]
        assert st.st_size == int(rec["bytes"]) and st.st_mtime_ns == int(
            rec["mtime_ns"]
        )


def benchmark():
    ours = pd.concat(
        [df(p) for p in sorted((R / "tables").glob("SPC0228__*.tsv.gz"))],
        ignore_index=True,
    )
    assert (
        ours["sample"].nunique() == 12
        and ours["gene_key"].nunique() == 1502
        and len(ours) == 18024
    )
    ref = df(B / "gene_pi_plotting_table.tsv")
    ref = ref[ref["all12_common_mask_eligible"].astype(str) == "True"].copy()
    ref["gene_key"] = ref["gene_id"].apply(
        lambda x: json.dumps(x.split("|"), separators=(",", ":"))
    )
    m = ours.merge(
        ref[
            [
                "sample",
                "gene_key",
                "gene_pi_common_all12",
                "all12_common_callable_bases",
            ]
        ],
        on=["sample", "gene_key"],
        validate="one_to_one",
    )
    assert len(m) == 18024
    m["reference_pi"] = pd.to_numeric(m["gene_pi_common_all12"])
    m["absolute_difference"] = abs(m["pi"] - m["reference_pi"])
    table(
        "diagnostics/SPC0228_benchmark_comparison.tsv.gz",
        m[
            [
                "sample",
                "gene_key",
                "retained_bases",
                "all12_common_callable_bases",
                "pi",
                "reference_pi",
                "absolute_difference",
            ]
        ],
    )
    assert (m["retained_bases"] == m["all12_common_callable_bases"]).all()
    assert np.allclose(m["pi"], m["reference_pi"], atol=1e-12, rtol=1e-10)
    js(
        "benchmark_validation.json",
        dict(
            all_passed=True,
            samples=12,
            genes=1502,
            comparisons=len(m),
            absolute_tolerance=1e-12,
            relative_tolerance=1e-10,
            max_absolute_difference=float(m["absolute_difference"].max()),
            denominators_identical=True,
            interpretation="Same float32 stored clonality promoted to float64 before averaging; tolerances allow text serialization roundoff only",
        ),
    )
    log(
        "SPC0228_benchmark",
        "COMPLETED",
        max_absolute_difference=float(m["absolute_difference"].max()),
        comparisons=len(m),
    )


def main():
    assert json.loads((R / "provenance/preflight_validation.json").read_text())[
        "all_passed"
    ]
    assert json.loads((R / "implementation_checks.json").read_text())["all_passed"]
    selected = read(R / "selected_species.tsv")
    md = {r["sample_id"]: r for r in read(G / "inputs/samples.tsv")}
    inventory = {r["path"]: r for r in read(R / "input_manifest.tsv")}
    lengths = {
        t[0]: int(t[1])
        for t in (
            l.split("\t")
            for l in Path(
                str(G / "instrain_reference/combined_375_representatives.fasta")
                + ".fai"
            )
            .read_text()
            .splitlines()
        )
    }
    genes = read(A / "selected_matched_genes.tsv")
    allgenes = read(A / "candidate_reference_genes.tsv")
    overlap = overlap_flags(allgenes)
    sig = signature(
        [
            Path(__file__),
            Path(__file__).resolve().parent / "05_gene_diversity_common.py",
            R / "config.json",
            R / "input_manifest.tsv",
            R / "selection_manifest.json",
        ]
    )
    ss = {r["species_id"]: r["eligible_samples"].split(";") for r in selected}
    # Gate full primary calculation on complete benchmark, using the exact production extraction function.
    for s in ss["SPC0228"]:
        extract(s, ["SPC0228"], sig, inventory, genes, lengths, md, overlap)
    benchmark()
    samples = sorted({s for sid in ss if sid != "SPC0228" for s in ss[sid]})
    for s in samples:
        extract(
            s,
            [sid for sid in ss if sid != "SPC0228" and s in ss[sid]],
            sig,
            inventory,
            genes,
            lengths,
            md,
            overlap,
        )
    allrows = pd.concat(
        [df(p) for p in sorted((R / "tables").glob("SPC*__*.tsv.gz"))],
        ignore_index=True,
    )
    assert not allrows.duplicated(
        ["species_id", "gene_key", "sample", "min_coverage"]
    ).any()
    primary = allrows[allrows["min_coverage"] == 5].copy()
    assert primary["gene_key"].nunique() == 8887
    assert len(primary) == sum(
        int(x["n_matched_genes"]) * int(x["n_eligible_samples"]) for x in selected
    )
    table("matched_gene_pi.tsv.gz", primary)
    table("sensitivity_matched_gene_pi.tsv.gz", allrows[allrows["min_coverage"] == 10])
    spots = []
    recons = []
    for p in sorted((R / "diagnostics").glob("SPC*__*.json")):
        z = json.loads(p.read_text())
        spots += z["spot_checks"]
        recons.append(z["reconstruction"])
    table("diagnostics/independent_gene_spot_checks.tsv", spots)
    table("diagnostics/population_reconstruction.tsv", recons)
    checkpoint(
        "calculate",
        sig,
        [
            "matched_gene_pi.tsv.gz",
            "sensitivity_matched_gene_pi.tsv.gz",
            "benchmark_validation.json",
            "diagnostics/independent_gene_spot_checks.tsv",
            "diagnostics/population_reconstruction.tsv",
        ],
    )


if __name__ == "__main__":
    execute("calculate", main)
