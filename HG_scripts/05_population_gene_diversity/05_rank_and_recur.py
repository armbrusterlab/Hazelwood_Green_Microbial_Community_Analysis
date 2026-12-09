"""Rank matched gene diversity, assess across-sample/site recurrence and sensitivity,
    and join functional and stop-allele evidence into candidate and summary tables.

Usage:
    python3 05_rank_and_recur.py \
        --output-dir /path/to/output_dir \
        --population-dir /path/to/population_dir \
        --catalog-run-dir /path/to/catalog_run_dir \
        --readiness-dir /path/to/readiness_dir \
        --benchmark-dir /path/to/benchmark_dir \
        --codon-dir /path/to/codon_dir

Requirements:
    Local 05_gene_diversity_common.py and 05_reference_context.py module, NumPy, pandas, SciPy, pysam and Biopython through
    the helper; matched pi tables, frozen config, accepted gene-function annotations,
    shared-codon/stop evidence and benchmark validation.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Rank matched gene diversity, assess across-sample/site recurrence and sensitivity,     and join functional and stop-allele evidence into candidate and summary tables.')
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
from scipy.stats import rankdata, spearmanr
from fractions import Fraction


def rank_values(values):
    x = np.asarray(values, dtype=float)
    if not len(x) or not np.all(np.isfinite(x)):
        raise ValueError("Missing/nonfinite matched pi")
    p = (rankdata(x, method="average") - 0.5) / len(x)
    return p, (p >= 0.90) & (x > 0), (p <= 0.10)


def rank_table(data):
    data = data.copy()
    data["percentile"] = np.nan
    data["upper"] = False
    data["lower"] = False
    for _, idx in data.groupby(["species_id", "sample"]).groups.items():
        p, u, l = rank_values(data.loc[idx, "pi"])
        data.loc[idx, "percentile"] = p
        data.loc[idx, "upper"] = u
        data.loc[idx, "lower"] = l
    return data


def recurrence(data):
    rows = []
    loso = []
    for (sid, k), sub in data.groupby(["species_id", "gene_key"], sort=True):
        r = dict(
            species_id=sid,
            gene_key=k,
            scaffold=sub.iloc[0]["scaffold"],
            gene=sub.iloc[0]["gene"],
            samples=len(sub),
            eligible_sites=sub["site"].nunique(),
            pi_median=sub["pi"].median(),
            pi_min=sub["pi"].min(),
            pi_max=sub["pi"].max(),
            percentile_median=sub["percentile"].median(),
            percentile_min=sub["percentile"].min(),
            percentile_max=sub["percentile"].max(),
            relative_coverage_median=sub["relative_coverage"].median(),
            matched_coverage_median=sub["matched_mean_coverage"].median(),
            retained_bases=int(sub.iloc[0]["retained_bases"]),
            gene_length=int(sub.iloc[0]["gene_length"]),
            partial_status=sub.iloc[0]["partial_status"],
            overlap=bool(sub.iloc[0]["overlap"]),
            short_retained_sequence=bool(sub.iloc[0]["short_retained_sequence"]),
        )
        r["coverage_review_flag"] = (
            r["relative_coverage_median"] < 0.5 or r["relative_coverage_median"] > 2
        )
        for d in ["upper", "lower"]:
            site_counts = sub.groupby("site")[d].agg(["sum", "size"])
            exact = {
                site: Fraction(int(z["sum"]), int(z["size"]))
                for site, z in site_counts.iterrows()
            }
            nsite = sum(value > 0 for value in exact.values())
            exact_score = sum(exact.values(), Fraction()) / len(exact)
            score = float(exact_score)
            r.update(
                {
                    d + "_count": int(sub[d].sum()),
                    d + "_fraction": float(sub[d].mean()),
                    d + "_sites": nsite,
                    d + "_site_balanced": score,
                    "recurrent_" + d: exact_score >= Fraction(1, 2) and nsite >= 2,
                }
            )
            leave = []
            labels = []
            for omitted in exact:
                reduced = {
                    site: value for site, value in exact.items() if site != omitted
                }
                exact_leave = sum(reduced.values(), Fraction()) / len(reduced)
                ls = float(exact_leave)
                lab = (
                    exact_leave >= Fraction(1, 2)
                    and sum(value > 0 for value in reduced.values()) >= 2
                )
                leave.append(ls)
                labels.append(lab)
                loso.append(
                    dict(
                        species_id=sid,
                        gene_key=k,
                        direction=d,
                        omitted_site=omitted,
                        remaining_sites=len(reduced),
                        site_balanced_recurrence=ls,
                        recurrent=lab,
                    )
                )
            r.update(
                {
                    d + "_loso_min": min(leave),
                    d + "_loso_max": max(leave),
                    d + "_loso_candidate_fraction": float(np.mean(labels)),
                }
            )
        rows.append(r)
    return pd.DataFrame(rows), pd.DataFrame(loso)


def candidates(rec, d):
    return rec[rec["recurrent_" + d]].sort_values(
        [d + "_site_balanced", d + "_sites", "percentile_median", "gene_key"],
        ascending=[False, False, d == "lower", True],
    )


def functional_scores(rec, functions, species):
    # Repeat domains collapse per gene/function; genes/paralogs remain distinct. Each species has equal cross-species weight.
    f = functions[
        ["gene_key", "species_id", "engine", "function_id", "function_name"]
    ].drop_duplicates(["gene_key", "engine", "function_id"])
    merged = f.merge(rec, on=["gene_key", "species_id"], validate="many_to_one")
    features = (
        f[["engine", "function_id"]]
        .drop_duplicates()
        .sort_values(["engine", "function_id"])
    )
    out = []
    groups = {
        (e, fun, sid): z
        for (e, fun, sid), z in merged.groupby(["engine", "function_id", "species_id"])
    }
    for feature in features.itertuples(index=False):
        for sid in species:
            sub = groups.get((feature.engine, feature.function_id, sid))
            r = dict(
                engine=feature.engine,
                function_id=feature.function_id,
                species_id=sid,
                evaluation_state=(
                    "PRESENT_AND_EVALUABLE"
                    if sub is not None
                    else "ANNOTATION_UNRESOLVED_OR_INSUFFICIENT"
                ),
                reference_availability=(
                    "function_observed_in_retained_reference_genes"
                    if sub is not None
                    else "not_found_in_searched_retained_reference_subset;unretained_reference_annotation_incomplete"
                ),
                evaluated_gene_count=0 if sub is None else len(sub),
            )
            if sub is None:
                r.update(
                    gene_keys="",
                    upper_score=np.nan,
                    lower_score=np.nan,
                    upper_recurrent_gene_fraction=np.nan,
                    lower_recurrent_gene_fraction=np.nan,
                    upper_recurrent_genes=np.nan,
                    lower_recurrent_genes=np.nan,
                    pi_median=np.nan,
                    percentile_median=np.nan,
                    relative_coverage_median=np.nan,
                    coverage_review_genes=np.nan,
                    nonoverlap_genes=0,
                    nonoverlap_upper_score=np.nan,
                    nonoverlap_lower_score=np.nan,
                    nonoverlap_state="UNAVAILABLE",
                )
            else:
                no = sub[~sub["overlap"]]
                r.update(
                    gene_keys=";".join(sorted(sub["gene_key"])),
                    upper_score=sub["upper_site_balanced"].mean(),
                    lower_score=sub["lower_site_balanced"].mean(),
                    upper_recurrent_gene_fraction=sub["recurrent_upper"].mean(),
                    lower_recurrent_gene_fraction=sub["recurrent_lower"].mean(),
                    upper_recurrent_genes=int(sub["recurrent_upper"].sum()),
                    lower_recurrent_genes=int(sub["recurrent_lower"].sum()),
                    pi_median=sub["pi_median"].median(),
                    percentile_median=sub["percentile_median"].median(),
                    relative_coverage_median=sub["relative_coverage_median"].median(),
                    coverage_review_genes=int(sub["coverage_review_flag"].sum()),
                    nonoverlap_genes=len(no),
                    nonoverlap_upper_score=no["upper_site_balanced"].mean(),
                    nonoverlap_lower_score=no["lower_site_balanced"].mean(),
                    nonoverlap_state="EVALUABLE" if len(no) else "UNAVAILABLE",
                )
            out.append(r)
    fs = pd.DataFrame(out)
    cross = []
    for (e, fun), sub in fs.groupby(["engine", "function_id"]):
        good = sub[sub["evaluated_gene_count"] > 0]
        names = functions[
            (functions["engine"] == e) & (functions["function_id"] == fun)
        ]["function_name"].unique()
        r = dict(
            engine=e,
            function_id=fun,
            function_names=" | ".join(sorted(names)),
            name_conflict=len(names) > 1,
            evaluated_species=len(good),
            single_copy_species=int((good["evaluated_gene_count"] == 1).sum()),
            multiple_copy_species=int((good["evaluated_gene_count"] > 1).sum()),
            evaluated_genes=int(good["evaluated_gene_count"].sum()),
            nonoverlap_evaluated_species=int((good["nonoverlap_genes"] > 0).sum()),
        )
        for d in ["upper", "lower"]:
            r.update(
                {
                    d + "_mean": good[d + "_score"].mean(),
                    d + "_min": good[d + "_score"].min(),
                    d + "_max": good[d + "_score"].max(),
                    d
                    + "_supporting_species": int(
                        (good[d + "_recurrent_genes"] > 0).sum()
                    ),
                    d
                    + "_cross_species_candidate": int(
                        (good[d + "_recurrent_genes"] > 0).sum()
                    )
                    >= 3,
                    "nonoverlap_"
                    + d
                    + "_mean": good["nonoverlap_" + d + "_score"].mean(),
                    "nonoverlap_"
                    + d
                    + "_change": good["nonoverlap_" + d + "_score"].mean()
                    - good[d + "_score"].mean(),
                }
            )
        cross.append(r)
    return fs, pd.DataFrame(cross)


def annotation_availability(ranks, rec, functions):
    ann = defaultdict(set)
    for r in functions.itertuples():
        ann[r.gene_key].add(r.engine)
    availability = []
    for (sid, sample), sub in ranks.groupby(["species_id", "sample"]):
        for group, part in [
            ("all", sub),
            ("upper", sub[sub["upper"]]),
            ("lower", sub[sub["lower"]]),
        ]:
            ko = sum("kofam" in ann[k] for k in part["gene_key"])
            pf = sum("pfam" in ann[k] for k in part["gene_key"])
            either = sum(bool(ann[k]) for k in part["gene_key"])
            availability.append(
                dict(
                    species_id=sid,
                    sample=sample,
                    group=group,
                    genes=len(part),
                    searched_by_both_engines=len(part),
                    accepted_KO_genes=ko,
                    accepted_Pfam_genes=pf,
                    any_accepted_annotation=either,
                    unresolved_genes=len(part) - either,
                    annotated_fraction=either / len(part) if len(part) else np.nan,
                )
            )
    for sid, sub in rec.groupby("species_id"):
        for group, part in [
            ("recurrent_upper", sub[sub["recurrent_upper"]]),
            ("recurrent_lower", sub[sub["recurrent_lower"]]),
        ]:
            ko = sum("kofam" in ann[k] for k in part["gene_key"])
            pf = sum("pfam" in ann[k] for k in part["gene_key"])
            either = sum(bool(ann[k]) for k in part["gene_key"])
            availability.append(
                dict(
                    species_id=sid,
                    sample="ALL_ELIGIBLE_SAMPLES",
                    group=group,
                    genes=len(part),
                    searched_by_both_engines=len(part),
                    accepted_KO_genes=ko,
                    accepted_Pfam_genes=pf,
                    any_accepted_annotation=either,
                    unresolved_genes=len(part) - either,
                    annotated_fraction=either / len(part) if len(part) else np.nan,
                )
            )
    return pd.DataFrame(availability)


def stop_state(rows, expected):
    if expected == 0:
        return "NO_CATALOGUED_CANDIDATE", False, False
    if len(rows) < expected:
        return (
            (
                "SUPPORTED_PARTIAL"
                if any(r["support_status"] == "stop_supported" for r in rows)
                else "MISSING_EVIDENCE"
            ),
            False,
            any(r["support_status"] == "stop_supported" for r in rows),
        )
    adequate = {"stop_supported", "stop_detected_below_screen", "stop_not_observed"}
    fully = all(r["support_status"] in adequate for r in rows)
    pos = any(r["support_status"] == "stop_supported" for r in rows)
    if pos:
        return (
            ("SUPPORTED_FULLY_ASSESSED" if fully else "SUPPORTED_PARTIAL"),
            fully,
            True,
        )
    if fully:
        return "ADEQUATELY_EVALUATED_NO_SUPPORTED_STOP", True, False
    if any(r["support_status"] == "validation_error" for r in rows):
        return "VALIDATION_ERROR_OR_CONFLICT", False, False
    return "INADEQUATE_LOCAL_COVERAGE", False, False


def event_key(r):
    coord = [int(x) for x in r["codon_coordinates"].split(",")]
    seq = r["candidate_stop_codon"]
    if r.get("strand", "+") == "-":
        seq = seq.translate(str.maketrans("ACGT", "TGCA"))
    return json.dumps(
        [r["cluster"], r["scaffold"], sorted(zip(coord, seq))], separators=(",", ":")
    )


def substitution_event_key(r):
    coords = [int(x) for x in r["codon_coordinates"].split(",")]
    ref = r["reference_codon"]
    alt = r["candidate_stop_codon"]
    comp = str.maketrans("ACGT", "TGCA")
    changes = []
    for position, a, b in zip(coords, ref, alt):
        if a == b:
            continue
        if r.get("strand", "+") == "-":
            a = a.translate(comp)
            b = b.translate(comp)
        changes.append((position, a, b))
    return json.dumps(
        [r["cluster"], r["scaffold"], sorted(changes)], separators=(",", ":")
    )


def stop_overlay(ranks, rec, species):
    catalog = read(C / "shared_candidate_codon_catalog.tsv")
    bycod = {r["codon_id"]: r for r in catalog}
    bygene = defaultdict(list)
    samples = defaultdict(list)
    results = read(C / "shared_stop_allele_sample_results.tsv")
    source = []
    for r in results:
        if r["cluster"] not in species:
            continue
        cat = bycod[r["codon_id"]]
        k = json.dumps([r["cluster"], r["scaffold"], r["gene"]], separators=(",", ":"))
        r = dict(r, gene_key=k, strand=cat["strand"])
        status = r["support_status"]
        if status in [
            "stop_supported",
            "stop_detected_below_screen",
            "stop_not_observed",
        ]:
            n = int(r["complete_codon_fragments"])
            st = int(r["candidate_stop_fragments"])
            freq = float(r["candidate_stop_frequency"])
            assert n >= 10 and abs(freq - st / n) < 1e-12
            assert (status == "stop_supported") == (st >= 3 and freq >= 0.05)
            assert (status == "stop_not_observed") == (st == 0)
        elif status == "insufficient_local_coverage":
            assert int(r["complete_codon_fragments"]) < 10
        else:
            assert status == "validation_error"
        r["event_key"] = event_key(r)
        r["substitution_event_key"] = substitution_event_key(r)
        samples[k, r["sample"]].append(r)
        source.append(r)
    for cat in catalog:
        if cat["cluster"] in species:
            k = json.dumps(
                [cat["cluster"], cat["scaffold"], cat["gene"]], separators=(",", ":")
            )
            for stop in cat["candidate_stop_codons"].split(","):
                bygene[k].append((cat["codon_id"], stop))
    out = []
    for r in ranks.itertuples():
        ev = samples[r.gene_key, r.sample]
        state, fully, pos = stop_state(ev, len(bygene[r.gene_key]))
        out.append(
            dict(
                species_id=r.species_id,
                gene_key=r.gene_key,
                sample=r.sample,
                site=r.site,
                pi=r.pi,
                percentile=r.percentile,
                matched_mean_coverage=r.matched_mean_coverage,
                relative_coverage=r.relative_coverage,
                catalogued_alleles=len(bygene[r.gene_key]),
                inspected_alleles=len(ev),
                state=state,
                fully_assessed=fully,
                supported=pos,
                adequate_alleles=sum(
                    x["support_status"]
                    in [
                        "stop_supported",
                        "stop_detected_below_screen",
                        "stop_not_observed",
                    ]
                    for x in ev
                ),
                supported_alleles=sum(
                    x["support_status"] == "stop_supported" for x in ev
                ),
                partial_CDS=r.partial_status != "00",
            )
        )
    context = pd.DataFrame(out)
    summary = []
    for k, sub in context.groupby("gene_key"):
        full = sub[sub["fully_assessed"]]
        supported_full = int(full["supported"].sum())
        ncat = int(sub.iloc[0]["catalogued_alleles"])
        summary.append(
            dict(
                species_id=sub.iloc[0]["species_id"],
                gene_key=k,
                catalogued_alleles=ncat,
                eligible_samples=len(sub),
                fully_assessed_samples=len(full),
                supported_fully_assessed_samples=supported_full,
                supported_any_samples=int(sub["supported"].sum()),
                supported_partial_samples=int(
                    (sub["state"] == "SUPPORTED_PARTIAL").sum()
                ),
                conditional_support_fraction=(
                    supported_full / len(full) if len(full) else np.nan
                ),
                state_counts=json.dumps(dict(Counter(sub["state"])), sort_keys=True),
                catalogue_state=(
                    "CATALOGUED_CANDIDATE" if ncat else "NO_CATALOGUED_CANDIDATE"
                ),
            )
        )
    retained = set(rec["gene_key"])
    excluded = []
    for cat in catalog:
        if cat["cluster"] not in species:
            continue
        k = json.dumps(
            [cat["cluster"], cat["scaffold"], cat["gene"]], separators=(",", ":")
        )
        if k not in retained:
            excluded.append(
                dict(
                    **cat,
                    gene_key=k,
                    exclusion_reason="fails_five_coverage_shared_gene_mask"
                )
            )
    table("stop_sample_context.tsv.gz", context)
    table(
        "stop_context.tsv",
        pd.DataFrame(summary).merge(
            rec[
                [
                    "gene_key",
                    "pi_median",
                    "percentile_median",
                    "upper_site_balanced",
                    "lower_site_balanced",
                    "partial_status",
                ]
            ],
            on="gene_key",
            validate="one_to_one",
        ),
    )
    table("excluded_stop_genes.tsv", excluded)
    table("diagnostics/stop_source_evidence.tsv.gz", source)
    # Unique genomic allele events distinct from overlapping gene consequences.
    src = pd.DataFrame(source)
    eventrows = []
    for (event, sample), sub in src.groupby(["event_key", "sample"]):
        eventrows.append(
            dict(
                event_key=event,
                sample=sample,
                species_id=sub.iloc[0]["cluster"],
                gene_consequences=sub["gene_key"].nunique(),
                gene_keys=";".join(sorted(sub["gene_key"].unique())),
                support_states=";".join(sorted(sub["support_status"].unique())),
                supported_any=bool((sub["support_status"] == "stop_supported").any()),
            )
        )
    table("stop_genomic_events.tsv.gz", eventrows)
    nucleotide_events = []
    for (event, sample), sub in src.groupby(["substitution_event_key", "sample"]):
        nucleotide_events.append(
            dict(
                substitution_event_key=event,
                sample=sample,
                species_id=sub.iloc[0]["cluster"],
                gene_consequences=sub["gene_key"].nunique(),
                codon_allele_consequences=sub["event_key"].nunique(),
                gene_keys=";".join(sorted(sub["gene_key"].unique())),
                support_states=";".join(sorted(sub["support_status"].unique())),
                supported_any=bool((sub["support_status"] == "stop_supported").any()),
            )
        )
    table("stop_nucleotide_events.tsv.gz", nucleotide_events)
    return context


def sensitivity(primary, sens, selected):
    status = []
    cor = []
    agree = []
    ranksout = []
    recout = []
    for r in selected:
        sid = r["species_id"]
        n = int(r["n_matched_genes_10x"])
        eligible = sid in ["SPC0072", "SPC0349"]
        assert eligible == (n >= 200)
        status.append(
            dict(
                species_id=sid,
                state="ESTIMABLE" if eligible else "NOT_ESTIMABLE",
                original_samples=int(r["n_eligible_samples"]),
                primary_genes=int(r["n_matched_genes"]),
                ten_coverage_genes=n,
                genes_lost=int(r["n_matched_genes"]) - n,
                reason=(
                    ">=200 genes; fixed original samples; reduced universe compared"
                    if eligible
                    else "fewer_than_200_matched_genes_at_10x"
                ),
            )
        )
        if not eligible:
            continue
        s = sens[sens["species_id"] == sid]
        keys = set(s["gene_key"])
        p = primary[(primary["species_id"] == sid) & primary["gene_key"].isin(keys)]
        p = rank_table(p)
        s = rank_table(s)
        pr, _ = recurrence(p)
        sr, _ = recurrence(s)
        joined = pr.merge(
            sr, on="gene_key", suffixes=("_5x_reduced", "_10x"), validate="one_to_one"
        )
        for sample in s["sample"].unique():
            m = p[p["sample"] == sample][["gene_key", "percentile"]].merge(
                s[s["sample"] == sample][["gene_key", "percentile"]],
                on="gene_key",
                validate="one_to_one",
            )
            rho = spearmanr(m["percentile_x"], m["percentile_y"]).correlation
            cor.append(
                dict(
                    species_id=sid,
                    sample=sample,
                    genes=len(m),
                    spearman_rank_correlation=rho,
                    correlation_state=(
                        "CONSTANT_RANKS" if not np.isfinite(rho) else "ESTIMABLE"
                    ),
                )
            )
        for d in ["upper", "lower"]:
            a = joined["recurrent_" + d + "_5x_reduced"]
            b = joined["recurrent_" + d + "_10x"]
            inter = int((a & b).sum())
            union = int((a | b).sum())
            agree.append(
                dict(
                    species_id=sid,
                    direction=d,
                    genes=n,
                    recurrent_5x_reduced=int(a.sum()),
                    recurrent_10x=int(b.sum()),
                    intersection=inter,
                    union=union,
                    jaccard=inter / union if union else np.nan,
                    label_agreement=float((a == b).mean()),
                )
            )
        for data, label in [(p, "5x_reduced"), (s, "10x")]:
            data = data.copy()
            data["analysis"] = label
            ranksout.append(data)
        joined["species_id"] = sid
        recout.append(joined)
    table("sensitivity_status.tsv", status)
    table("sensitivity_rank_correlations.tsv", cor)
    table("sensitivity_candidate_agreement.tsv", agree)
    table(
        "sensitivity_gene_sample_ranks.tsv.gz", pd.concat(ranksout, ignore_index=True)
    )
    table("sensitivity_gene_recurrence.tsv", pd.concat(recout, ignore_index=True))


def main():
    assert json.loads((R / "benchmark_validation.json").read_text())["all_passed"]
    files = [
        Path(__file__),
        Path(__file__).resolve().parent / "05_reference_context.py",
        Path(__file__).resolve().parent / "05_gene_diversity_common.py",
        R / "matched_gene_pi.tsv.gz",
        R / "sensitivity_matched_gene_pi.tsv.gz",
        R / "config.json",
        R / "gene_functions.tsv",
        C / "shared_stop_allele_sample_results.tsv",
        C / "shared_candidate_codon_catalog.tsv",
    ]
    sig = signature(files)
    if cached("analyze", sig):
        return
    primary = df(R / "matched_gene_pi.tsv.gz")
    ranks = rank_table(primary)
    table("gene_sample_ranks.tsv.gz", ranks)
    rec, loso = recurrence(ranks)
    table("gene_recurrence.tsv", rec)
    table("leave_one_site_out.tsv.gz", loso)
    for d in ["upper", "lower"]:
        table("recurrent_" + d + "_candidates.tsv", candidates(rec, d))
    functions = df(R / "gene_functions.tsv")
    selected = read(R / "selected_species.tsv")
    species = [r["species_id"] for r in selected]
    fs, fc = functional_scores(rec, functions, species)
    import importlib as _script_imports
    known_unretained = _script_imports.import_module('05_reference_context').known_unretained

    known = known_unretained(species, set(rec["gene_key"]))
    for idx, row in fs.iterrows():
        if (
            row["evaluated_gene_count"] == 0
            and (row["engine"], row["function_id"], row["species_id"]) in known
        ):
            fs.loc[idx, "evaluation_state"] = "PRESENT_BUT_NOT_RETAINED"
            fs.loc[idx, "reference_availability"] = (
                "exact_reference_protein_validated_existing_annotation;no_retained_evaluable_gene"
            )
    table("function_species_summary.tsv", fs)
    table(
        "function_evaluation.tsv",
        fs[
            [
                "engine",
                "function_id",
                "species_id",
                "evaluation_state",
                "reference_availability",
                "evaluated_gene_count",
            ]
        ],
    )
    table("function_cross_species_summary.tsv", fc)
    table(
        "annotation_availability_by_group.tsv",
        annotation_availability(ranks, rec, functions),
    )
    # Preserve all ambiguous functions and conflicting names; no winning assignment is invented.
    ambiguity = (
        functions.groupby(["gene_key", "engine"])["function_id"]
        .nunique()
        .reset_index(name="distinct_assignments")
    )
    table(
        "annotation_multiple_assignments.tsv",
        ambiguity[ambiguity["distinct_assignments"] > 1],
    )
    table("annotation_name_conflicts.tsv", fc[fc["name_conflict"]])
    sample_summary = (
        ranks.groupby(["species_id", "sample", "site", "depth_ft"])
        .agg(
            genes=("gene_key", "size"),
            upper_genes=("upper", "sum"),
            lower_genes=("lower", "sum"),
            zero_genes=("pi", lambda x: int((x == 0).sum())),
            pi_median=("pi", "median"),
        )
        .reset_index()
    )
    sample_summary["zero_fraction"] = (
        sample_summary["zero_genes"] / sample_summary["genes"]
    )
    table("sample_group_sizes.tsv", sample_summary)
    sensitivity(primary, df(R / "sensitivity_matched_gene_pi.tsv.gz"), selected)
    # Stop evidence is deliberately joined only after rank and recurrence files have been committed.
    context = stop_overlay(ranks, rec, species)
    ann = {k for k in functions["gene_key"]}
    summary = []
    for r in selected:
        sid = r["species_id"]
        sub = rec[rec["species_id"] == sid]
        summ = dict(r)
        summ.update(
            accepted_annotation_genes=sum(k in ann for k in sub["gene_key"]),
            unresolved_genes=sum(k not in ann for k in sub["gene_key"]),
            recurrent_upper_genes=int(sub["recurrent_upper"].sum()),
            recurrent_lower_genes=int(sub["recurrent_lower"].sum()),
            coverage_review_genes=int(sub["coverage_review_flag"].sum()),
            short_retained_genes=int(sub["short_retained_sequence"].sum()),
            overlapping_CDS=int(sub["overlap"].sum()),
        )
        summary.append(summ)
    table("species_summary.tsv", summary)
    outputs = [
        "known_unretained_function_evidence.tsv",
        "gene_sample_ranks.tsv.gz",
        "gene_recurrence.tsv",
        "leave_one_site_out.tsv.gz",
        "recurrent_upper_candidates.tsv",
        "recurrent_lower_candidates.tsv",
        "function_species_summary.tsv",
        "function_cross_species_summary.tsv",
        "function_evaluation.tsv",
        "annotation_availability_by_group.tsv",
        "annotation_multiple_assignments.tsv",
        "annotation_name_conflicts.tsv",
        "sample_group_sizes.tsv",
        "sensitivity_status.tsv",
        "sensitivity_rank_correlations.tsv",
        "sensitivity_candidate_agreement.tsv",
        "sensitivity_gene_sample_ranks.tsv.gz",
        "sensitivity_gene_recurrence.tsv",
        "stop_sample_context.tsv.gz",
        "stop_context.tsv",
        "excluded_stop_genes.tsv",
        "stop_genomic_events.tsv.gz",
        "stop_nucleotide_events.tsv.gz",
        "species_summary.tsv",
        "diagnostics/stop_source_evidence.tsv.gz",
    ]
    checkpoint("analyze", sig, outputs)


if __name__ == "__main__":
    execute("analyze", main)
