#!/usr/bin/env python3
"""Combine reviewed reference and local nifHDK proteins into unaligned single-gene and
    matched concatenation datasets, preserving source decisions and validating
    IDs/sequence hashes.

Usage:
    python3 06_prepare_HDK_dataset.py \
        --phylogeny-dir /path/to/phylogeny_dir \
        --review-dir /path/to/review_dir \
        --reliability-dir /path/to/reliability_dir \
        --output-dir /path/to/output_dir

Requirements:
    Biopython; reviewed reference inventories/locus associations and sequence FASTAs,
    local nifHDK reliability/eligibility tables, and candidate/audit provenance at the
    configured paths.
"""

import argparse as _cli_argparse
import sys as _hg_sys
import os as _hg_os
from pathlib import Path as _hg_Path

def build_parser():
    parser = _cli_argparse.ArgumentParser(description='Combine reviewed reference and local nifHDK proteins into unaligned single-gene and     matched concatenation datasets, preserving source decisions and validating     IDs/sequence hashes.')
    parser.add_argument("--phylogeny-dir", required=True, help='Phylogeny dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--review-dir", required=True, help='Review dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--reliability-dir", required=True, help='Reliability dir with the original workflow files.', metavar="PATH")
    parser.add_argument("--output-dir", required=True, help='Directory for this stage; resume stages also read existing files here.', metavar="PATH")
    return parser

_cli = build_parser().parse_args()




# Configuration: original database/reference resources and input/output directories.

# Paths are supplied by this script's command-line arguments.

from pathlib import Path
from collections import defaultdict, Counter
from datetime import datetime, timezone
import csv
import hashlib
import json
import platform
from Bio import SeqIO
import Bio

BASE = _hg_Path(_cli.phylogeny_dir)
REF = _hg_Path(_cli.review_dir)
LOCAL = _hg_Path(_cli.reliability_dir)
OUT = _hg_Path(_cli.output_dir)
GENES = ["nifH", "nifD", "nifK"]
EXPECTED = {
    "SPC0093",
    "SPC0095",
    "SPC0108",
    "SPC0150",
    "SPC0154",
    "SPC0170",
    "SPC0183",
    "SPC0189",
}
inputs = {}
checks = []


def sha(s):
    return hashlib.sha256(s.encode()).hexdigest()


def track(p):
    p = Path(p)
    inputs[str(p)] = hashlib.sha256(p.read_bytes()).hexdigest()
    return p


def read(p):
    with track(p).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, rows, fields=None):
    fields = fields or list(dict.fromkeys(k for r in rows for k in r))
    with (OUT / name).open("w") as f:
        w = csv.DictWriter(
            f, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        w.writeheader()
        w.writerows(rows)


def check(name, ok, detail=""):
    checks.append(dict(check=name, passed=bool(ok), detail=detail))
    if not ok:
        raise AssertionError((name, detail))


def normalized(s):
    return s[:-1] if s.endswith("*") else s


def main():
    OUT.mkdir(exist_ok=True)
    track(Path(__file__))
    refs = read(REF / "recommended_preliminary_references.tsv")
    inventory = read(REF / "candidate_inventory.tsv")
    associations = read(REF / "candidate_locus_associations.tsv")
    qualities = {
        (r["sequence_id"], r["gene"]): r
        for r in read(REF / "sequence_quality_and_identity.tsv")
    }
    proposals = {r["system_id"]: r for r in read(REF / "proposed_HDK_triplets.tsv")}
    hashes = {r["sequence_id"]: r for r in read(REF / "identical_sequence_groups.tsv")}
    unique = {
        r.id: str(r.seq)
        for r in SeqIO.parse(track(REF / "combined_unique.faa"), "fasta")
    }
    rfastas = {
        g: SeqIO.to_dict(
            SeqIO.parse(track(REF / ("recommended_" + g + ".faa")), "fasta")
        )
        for g in GENES
    }
    genome_rows = read(LOCAL / "nifHDK_concatenation_eligibility.tsv")
    protein_rows = read(LOCAL / "nifHDK_reliability.tsv")
    prior_rows = read(BASE / "sequence_review/sequence_eligibility.tsv")
    check(
        "14_recommended_references",
        len(refs) == 14 and len(set(r["selection_order"] for r in refs)) == 14,
    )
    check(
        "exact_recommended_FASTA_record_sets",
        all(
            set(rfastas[g]) == {f'R{int(r["selection_order"]):02}_{g}' for r in refs}
            for g in GENES
        ),
    )
    approved = [r for r in genome_rows if r["primary_HDK_eligible"] == "True"]
    check("exact_eight_approved_MAGs", {r["genome_id"] for r in approved} == EXPECTED)
    special = next(r for r in genome_rows if r["genome_id"] == "SPC0077")
    check(
        "SPC0077_original_hold_preserved",
        special["primary_HDK_eligible"] == "False"
        and special["HDK_gene_identity_integrity_and_local_system_ready"] == "True",
    )
    entries = []
    sequences = {}
    gene_rows = []
    verification = []
    local_proteins = []
    local_genomes = []
    local_prior = []
    reference_mappings = []
    locus_mappings = []
    # Verify each reference against its original recommendation FASTA, full SHA256,
    # deduplicated sequence FASTA, quality record, and exact supported local system.
    for r in refs:
        order = int(r["selection_order"])
        tip = f"REF{order:02}_" + r["contig"].replace(".", "_")
        t = proposals[r["system_id"]]
        check(
            f"{tip}_supported_system",
            t["status"].startswith("provisional_same_locus")
            and t["H_D_K_complete"] == "True",
        )
        entry = dict(
            input_tip_id=tip,
            tip_type="reference",
            display_label=r["reference_label"],
            source_genome_id=r["genome_ids"],
            system_id=r["system_id"],
            reference_selection_order=order,
            source_primary_HDK_eligible="not_assessed_in_local_MAG_review",
            source_eligibility_status=r["status"],
            dataset_inclusion="preliminary_reference_with_provisional_H_subtype",
            host_assignment_status="source_record_association_only",
            composition_flags="not_assessed_in_new_reference_review",
            eligibility_caveats=r["caveats"],
            H_subtype_status="provisional_nif_system_associated_H;sequence_only_nifH_vnfH_unresolved",
            evidence_records=r["evidence_records"],
        )
        sequences[tip] = {}
        for g in GENES:
            sid = r[g + "_sequence_id"]
            fid = f"R{order:02}_{g}"
            s = str(rfastas[g][fid].seq)
            h = hashes[sid]["sequence_sha256"]
            q = qualities[sid, g]
            check(
                f"{tip}_{g}_FASTA_manifest_SHA256",
                s == unique[sid]
                and sha(s) == h
                and g in hashes[sid]["genes"].split(";")
                and sid == t[g + "_sequence_ids"],
            )
            check(
                f"{tip}_{g}_intact",
                q["sequence_integrity_pass"] == "True"
                and not q["integrity_flags"]
                and "*" not in s,
            )
            check(
                f"{tip}_{g}_manifest_header",
                sid in rfastas[g][fid].description
                and r["system_id"] in rfastas[g][fid].description,
            )
            members = [
                a for a in inventory if a["gene"] == g and a["sequence_sha256"] == h
            ]
            check(
                f"{tip}_{g}_excluded_accession_absent",
                all(a["original_id"] != "EYT94270.1" for a in members),
            )
            entry[g + "_sequence_sha256"] = h
            entry[g + "_length_aa"] = len(s)
            entry[g + "_source_sequence_id"] = sid
            sequences[tip][g] = s
            verification.append(
                dict(
                    input_tip_id=tip,
                    gene=g,
                    manifest_sequence_id=sid,
                    FASTA_id=fid,
                    sequence_sha256=h,
                    length_aa=len(s),
                    verified=True,
                )
            )
            gene_rows.append(
                dict(
                    input_tip_id=tip,
                    gene=g,
                    source_sequence_id=sid,
                    source_FASTA=str(REF / ("recommended_" + g + ".faa")),
                    source_FASTA_record=fid,
                    sequence_sha256=h,
                    length_aa=len(s),
                    reference_quality_row_json=json.dumps(q, sort_keys=True),
                    reference_manifest_row_json=json.dumps(r, sort_keys=True),
                )
            )
            for a in members:
                reference_mappings.append(
                    dict(
                        input_tip_id=tip,
                        gene=g,
                        sequence_sha256=h,
                        mapping_kind="exact_sequence_inventory_identifier",
                        source=a["source"],
                        candidate_id=a["candidate_id"],
                        accession=a["original_id"],
                        original_header=a["original_header"],
                        selection=a["selection"],
                        association_status=a["association_status"],
                        reference_system_id=r["system_id"],
                        mapping_scope="protein_sequence_equivalence;not_unique_origin_or_same_genome_inference",
                    )
                )
                if a.get("original_descriptions_json"):
                    for alt in json.loads(a["original_descriptions_json"]):
                        reference_mappings.append(
                            dict(
                                input_tip_id=tip,
                                gene=g,
                                sequence_sha256=h,
                                mapping_kind="original_nr_identical_hit_alias",
                                source=a["source"],
                                candidate_id=a["candidate_id"],
                                accession=alt.get("accession", ""),
                                original_header=alt.get("title", ""),
                                selection=a["selection"],
                                reference_system_id=r["system_id"],
                                alias_details_json=json.dumps(alt, sort_keys=True),
                                mapping_scope="protein_sequence_equivalence;not_unique_origin_or_same_genome_inference",
                            )
                        )
            for a in associations:
                if a["gene"] == g and a["sequence_sha256"] == h:
                    locus_mappings.append(
                        dict(
                            input_tip_id=tip,
                            reference_system_id=r["system_id"],
                            mapping_scope="observed_exact_protein_occurrence;not_all_occurrences_are_this_tip_genome",
                            **a,
                        )
                    )
        entries.append(entry)
    cache = {}
    for a in sorted(approved + [special], key=lambda r: r["genome_id"]):
        gid = a["genome_id"]
        tip = "SPC0077_associated_nif_locus" if gid == "SPC0077" else gid
        local_genomes.append(dict(dataset_input_tip_id=tip, **a))
        entry = dict(
            input_tip_id=tip,
            tip_type=(
                "associated_local_locus" if gid == "SPC0077" else "approved_local_MAG"
            ),
            display_label=tip,
            source_genome_id=gid,
            representative_mag_id=a["representative_mag_id"],
            source_primary_HDK_eligible=a["primary_HDK_eligible"],
            source_eligibility_status=a["concatenation_recommendation"],
            dataset_inclusion=(
                "explicitly_requested_associated_locus;primary_genome_concatenation_hold_retained"
                if gid == "SPC0077"
                else "approved_local_MAG_reviewed_copies"
            ),
            host_assignment_status=a["host_assignment_status"],
            composition_flags=a["composition_flags"],
            eligibility_caveats=a["exclusion_or_uncertainty_reasons"],
            H_subtype_status="context_supported_Mo_system_associated_reductase;not_sequence_only_subtype_proof",
            genome_completeness=a["completeness"],
            genome_contamination=a["contamination"],
            genome_contig_count=a["contig_count"],
            evidence_records=str(LOCAL / "nifHDK_reliability.tsv")
            + ";"
            + str(LOCAL / "nifHDK_concatenation_eligibility.tsv"),
        )
        sequences[tip] = {}
        chosen = []
        for g in GENES:
            selected = a["selected_" + g]
            matches = [
                r
                for r in protein_rows
                if r["genome_id"] == gid
                and r["gene"] == g
                and r["protein_id"] == selected
            ]
            check(f"{tip}_{g}_unique_reviewed_copy", len(matches) == 1)
            p = matches[0]
            chosen.append(p)
            check(
                f"{tip}_{g}_review_eligibility",
                p["context_selected_copy"] == "True"
                and p["individual_gene_family_tree_eligible"] == "True"
                and (
                    gid == "SPC0077"
                    or (
                        p["primary_HDK_selected"] == "True"
                        and p["primary_HDK_eligible"] == "True"
                    )
                ),
            )
            path = p["protein_path"]
            if path not in cache:
                cache[path] = SeqIO.to_dict(SeqIO.parse(track(Path(path)), "fasta"))
            raw = str(cache[path][selected].seq)
            s = normalized(raw)
            check(
                f"{tip}_{g}_source_exact_hash",
                sha(raw) == p["protein_sha256"] and len(s) == int(p["length_aa"]),
            )
            check(
                f"{tip}_{g}_intact",
                "*" not in s
                and not (set(s) - set("ACDEFGHIKLMNPQRSTVWY"))
                and p["partial_flag"] == "00",
            )
            old = [
                r
                for r in prior_rows
                if r["genome_id"] == gid
                and r["gene"] == g
                and r["protein_id"] == selected
            ]
            check(
                f"{tip}_{g}_prior_inventory_match",
                len(old) == 1 and old[0]["protein_sha256"] == p["protein_sha256"],
            )
            local_proteins.append(dict(dataset_input_tip_id=tip, **p))
            local_prior.append(dict(dataset_input_tip_id=tip, **old[0]))
            entry[g + "_sequence_sha256"] = sha(s)
            entry[g + "_length_aa"] = len(s)
            entry[g + "_source_sequence_id"] = selected
            entry[g + "_conserved_site_variant_caveat"] = p[
                "conserved_site_variant_caveat"
            ]
            entry[g + "_composition_test"] = p["composition_test"]
            entry[g + "_composition_p_value_percent"] = p["composition_p_value_percent"]
            sequences[tip][g] = s
            gene_rows.append(
                dict(
                    input_tip_id=tip,
                    gene=g,
                    source_sequence_id=selected,
                    source_FASTA=path,
                    source_FASTA_record=selected,
                    raw_sequence_sha256=p["protein_sha256"],
                    sequence_sha256=sha(s),
                    length_aa=len(s),
                    source_review_row_json=json.dumps(p, sort_keys=True),
                    source_prior_eligibility_row_json=json.dumps(
                        old[0], sort_keys=True
                    ),
                )
            )
        check(f"{tip}_same_selected_contig", len({p["contig_id"] for p in chosen}) == 1)
        entry["system_id"] = (
            gid + ":" + chosen[0]["contig_id"] + ":reviewed_HDK_copy_set"
        )
        entries.append(entry)
    # A signature is an ordered tuple of three full-protein hashes, with boundaries
    # retained. Per-gene identity alone never triggers collapse of a complete tip.
    groups = defaultdict(list)
    for e in entries:
        sig = tuple(e[g + "_sequence_sha256"] for g in GENES)
        groups[sig].append(e)
        e["HDK_triplet_sha256"] = sha(json.dumps(sig, separators=(",", ":")))
    duplicates = []
    retained = []
    group_rows = []
    for n, (sig, ee) in enumerate(groups.items(), 1):
        locals_ = [e for e in ee if e["tip_type"] != "reference"]
        refs_ = [e for e in ee if e["tip_type"] == "reference"]
        keep = locals_ if locals_ else refs_[:1]
        retained.extend(keep)
        canonical = keep[0]["input_tip_id"]
        group_rows.append(
            dict(
                identity_group_id=f"HDK{n:03}",
                triplet_sha256=ee[0]["HDK_triplet_sha256"],
                member_count=len(ee),
                input_tip_ids=";".join(e["input_tip_id"] for e in ee),
                retained_tip_ids=";".join(e["input_tip_id"] for e in keep),
                reference_count=len(refs_),
                local_count=len(locals_),
                **{g + "_sha256": h for g, h in zip(GENES, sig)},
            )
        )
        for e in ee:
            kept = e in keep
            target = e["input_tip_id"] if kept else canonical
            duplicates.append(
                dict(
                    input_tip_id=e["input_tip_id"],
                    final_tip_id=target,
                    tip_type=e["tip_type"],
                    retained=kept,
                    action=(
                        "retained_local_identifier"
                        if kept and e["tip_type"] != "reference"
                        else (
                            "retained_reference_representative"
                            if kept
                            else "collapsed_identical_complete_reference_triplet"
                        )
                    ),
                    identity_group_id=f"HDK{n:03}",
                    triplet_sha256=e["HDK_triplet_sha256"],
                    display_label=e["display_label"],
                    source_genome_id=e["source_genome_id"],
                    system_id=e["system_id"],
                )
            )
    mapping = {r["input_tip_id"]: r["final_tip_id"] for r in duplicates}
    retained.sort(key=lambda e: (e["tip_type"] == "reference", e["input_tip_id"]))
    final = [dict(final_tip_id=e["input_tip_id"], **e) for e in retained]
    check(
        "all_local_identifiers_retained",
        {e["input_tip_id"] for e in retained if e["tip_type"] != "reference"}
        == EXPECTED | {"SPC0077_associated_nif_locus"},
    )
    check(
        "no_unlabelled_SPC0077_tip",
        "SPC0077" not in {e["input_tip_id"] for e in retained},
    )
    check(
        "all_23_requested_input_sets_accounted_for",
        len(entries) == 23 and len(duplicates) == 23,
    )
    for g in GENES:
        with (OUT / (g + ".faa")).open("w") as f:
            for e in retained:
                f.write(
                    ">"
                    + e["input_tip_id"]
                    + "\n"
                    + sequences[e["input_tip_id"]][g]
                    + "\n"
                )
        emitted = list(SeqIO.parse(OUT / (g + ".faa"), "fasta"))
        check(
            g + "_output_tip_order_and_hashes",
            [r.id for r in emitted] == [e["input_tip_id"] for e in retained]
            and all(
                sha(str(r.seq)) == e[g + "_sequence_sha256"]
                for r, e in zip(emitted, retained)
            ),
        )
    for rr in [gene_rows, verification, reference_mappings, locus_mappings]:
        for r in rr:
            r["final_tip_id"] = mapping[r["input_tip_id"]]
    write("final_tip_manifest.tsv", final)
    write("input_tip_manifest.tsv", entries)
    write("sequence_manifest.tsv", gene_rows)
    write("duplicate_mappings.tsv", duplicates)
    write("complete_triplet_identity_groups.tsv", group_rows)
    write("reference_manifest_verification.tsv", verification)
    write("reference_accession_mappings.tsv", reference_mappings)
    write("reference_locus_mappings.tsv", locus_mappings)
    write("local_protein_review_rows.tsv", local_proteins)
    write("local_genome_review_rows.tsv", local_genomes)
    write("local_prior_sequence_eligibility_rows.tsv", local_prior)
    used = {(r["genome_id"], r["gene"], r["protein_id"]) for r in local_proteins}
    exclusions = [
        dict(
            source="local_review",
            genome_id=p["genome_id"],
            gene=p["gene"],
            original_id=p["protein_id"],
            reason="not_in_eight_approved_MAG_copy_sets_or_explicit_SPC0077_locus",
            original_eligibility=p["primary_HDK_eligible"],
            original_flags=p["individual_exclusion_or_uncertainty"],
        )
        for p in protein_rows
        if (p["genome_id"], p["gene"], p["protein_id"]) not in used
    ]
    usedids = {r[g + "_sequence_id"] for r in refs for g in GENES}
    exclusions.extend(
        dict(
            source=r["source"],
            gene=r["gene"],
            original_id=r["original_id"],
            candidate_id=r["candidate_id"],
            reason="outside_14_recommended_reference_sequences",
            original_flags=r.get("integrity_flags", "")
            + ";"
            + r.get("family_flags", ""),
        )
        for r in inventory
        if r["sequence_id"] not in usedids
    )
    check(
        "EYT94270_explicitly_excluded",
        any(r["original_id"] == "EYT94270.1" for r in exclusions),
    )
    check(
        "all_source_file_hashes_unchanged",
        all(
            hashlib.sha256(Path(p).read_bytes()).hexdigest() == h
            for p, h in inputs.items()
        ),
        f"{len(inputs)} source files",
    )
    write("excluded_candidates.tsv", exclusions)
    write("validation_checks.tsv", checks)
    counts = dict(
        input_triplets=23,
        input_reference_triplets=14,
        approved_local_MAG_triplets=8,
        SPC0077_associated_loci=1,
        collapsed_reference_triplets=sum(r["retained"] == False for r in duplicates),
        final_tips=len(retained),
        final_reference_tips=sum(e["tip_type"] == "reference" for e in retained),
        retained_local_tips=9,
        distinct_complete_HDK_triplets=len(groups),
        total_protein_records=3 * len(retained),
        per_gene={
            g: dict(
                records=len(retained),
                distinct_sequences=len(
                    set(sequences[e["input_tip_id"]][g] for e in retained)
                ),
                total_aa=sum(len(sequences[e["input_tip_id"]][g]) for e in retained),
            )
            for g in GENES
        },
        duplicate_complete_triplet_groups=sum(len(ee) > 1 for ee in groups.values()),
        validation_checks_passed=len(checks),
        alignment_performed=False,
        tree_built=False,
    )
    (OUT / "final_sequence_counts.json").write_text(json.dumps(counts, indent=2) + "\n")
    (OUT / "provenance.json").write_text(
        json.dumps(
            dict(
                created_utc=datetime.now(timezone.utc).isoformat(),
                python=platform.python_version(),
                biopython=Bio.__version__,
                source_file_sha256=inputs,
                normalization="remove at most one terminal stop from local proteins only; verify raw and exported hashes; no amino acid corrections",
                duplicate_policy="Complete ordered H/D/K sequence identity only. Keep every local ID. Collapse reference copies onto an existing local tip if identical; otherwise keep first recommended reference and retain all mappings.",
                user_authorized_exception="SPC0077 included as associated locus only; original primary_HDK_eligible=False and host/NifK composition holds are preserved.",
            ),
            indent=2,
        )
        + "\n"
    )
    (OUT / "README.md").write_text(
        f"""# Preliminary unaligned nifHDK dataset

Prepared from 14 recommended reference loci, eight approved MAG sets and `SPC0077_associated_nif_locus`. The exact reviewed local copies were used; no held/unresolved additional candidate was admitted. EYT94270.1 is explicitly excluded.

Final counts: **{len(retained)} tips per gene, {3*len(retained)} protein records**, including {counts['final_reference_tips']} reference tips and nine local tips. There are {len(groups)} distinct complete triplet sequence signatures; {counts['collapsed_reference_triplets']} identical reference triplets were collapsed. `final_sequence_counts.json` gives per-gene unique-sequence counts. Individual gene duplicates are retained to keep the same tip set across H/D/K. Every local identifier is retained, including local triplet duplicates if present.

- `final_tip_manifest.tsv`: final tips, exact sequence IDs/hashes/lengths, retained review eligibility, composition/host and conserved-site caveats.
- `nifH.faa`, `nifD.faa`, `nifK.faa`: separate, unaligned proteins with identical tip names and order.
- `duplicate_mappings.tsv`: all 23 requested input tips and their final tip mappings, including retained entries. `complete_triplet_identity_groups.tsv` records all full-triplet identity groups.
- `reference_accession_mappings.tsv` and `reference_locus_mappings.tsv`: all matching inventory identifiers, original nr aliases and exact genomic occurrences for each reference protein, carried through to the final tip. Protein equivalence does not equate different genome origins. The reference's selected source locus is recorded separately.
- `reference_manifest_verification.tsv`: per-reference/per-gene FASTA, manifest, complete-hash and system checks.
- `sequence_manifest.tsv`: complete per-gene source and original review rows as JSON; the local review/prior-eligibility TSV snapshots preserve every original field and flag. Older conservative eligibility decisions are retained alongside the later HDK approval, not rewritten.
- `excluded_candidates.tsv`, `validation_checks.tsv`, `provenance.json`: exclusions, executed integrity checks and all source-file hashes.

SPC0077 remains **primary_HDK_eligible=False** in the original review. Its inclusion here is the explicitly requested associated-locus exception, not genome-host validation or promotion into the eight approved MAGs. Host association is favored but unique physical attachment remains unconfirmed; **NifK composition/model sensitivity is pending**. All reference H subtype assignments remain provisional. SPC0154/SPC0183 NifK conserved-site variants and SPC0170 limited genome completeness remain recorded. Reference context supported only by NFixDB coordinates and missing assembly accessions retain their source limitations.

{len(checks)} checks passed. All {len(inputs)} tracked source files remained unchanged. Reproduce with `python3 {Path(__file__).name}` from the parent directory. No alignment, trimming, concatenation, or tree inference was performed.
"""
    )
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    main()
