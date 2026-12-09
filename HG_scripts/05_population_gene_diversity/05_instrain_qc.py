#!/usr/bin/env python3
"""Check inStrain inputs and summarize or filter its saved results.

Usage:
    python3 05_instrain_qc.py \
        --catalog-fasta /path/to/catalog_fasta \
        --stb /path/to/stb \
        --bam-dir /path/to/bam_dir \
        --output-dir /path/to/output_dir \
        preflight

Requirements:
    Python 3, SAMtools for BAM header checks; explicit reference/STB/BAM/output
    arguments and thresholds, profile manifests and inStrain result tables.
"""

# Configuration: original database/reference resources and input/output directories.
# Paths are supplied by this script's command-line arguments.

import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

E = {}


def fail(message):
    raise ValueError(message)


def root():
    return Path(E["OUT_ROOT"])


def qc():
    return root() / "03_qc"


def read_tsv(path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames:
            fail(f"Missing TSV header: {path}")
        return reader.fieldnames, list(reader)


def write_tsv(path, fields, rows):
    temp = Path(str(path) + ".tmp")
    with temp.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)
    temp.replace(path)


def file_hash(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def fraction(value, label):
    n = number(value)
    if not math.isfinite(n) or not 0 <= n <= 1:
        fail(f"{label} must be a fraction in [0,1]; got {value!r}")
    return n


def manifest():
    return read_tsv(qc() / "sample_manifest.tsv")[1]


def table(directory, suffix):
    paths = sorted((Path(directory) / "output").glob("*" + suffix))
    if len(paths) != 1 or not paths[0].is_file() or paths[0].stat().st_size == 0:
        fail(
            f"Expected exactly one nonempty *{suffix} in {directory}/output; found {paths}"
        )
    return paths[0]


def preflight():
    if sys.version_info < (3, 8):
        fail("Python >=3.8 required")
    for key in ["THREADS", "MIN_COV", "EXPECTED_GENOMES", "EXPECTED_SAMPLES"]:
        if not re.fullmatch(r"\d+", E[key]):
            fail(f"{key} must be an integer")
    if int(E["THREADS"]) < 1 or int(E["MIN_COV"]) < 1:
        fail("THREADS and MIN_COV must be positive")
    for key in [
        "MIN_READ_ANI",
        "MIN_FREQ",
        "MIN_BREADTH",
        "MIN_CALLABLE_BREADTH",
        "MIN_SHARED_BREADTH",
    ]:
        fraction(E[key], key)
    if not 0 < number(E["FDR"]) < 1:
        fail("FDR must be >0 and <1")
    commands = [("profile", ["--min_cov", "--min_read_ani", "--min_freq", "--fdr"])]
    if E["RUN_COMPARE"] == "1":
        flags = ["--min_cov", "--min_freq", "--fdr"]
        if E["INSTRAIN_COMPARE_MODE"] == "database":
            flags += ["--stb", "--database_mode", "--breadth", "-cov"]
        else:
            commands.append(("genome_wide", ["--stb", "--IS"]))
        commands.append(("compare", flags))
    for command, flags in commands:
        help_text = (root() / "logs" / f"{command}_help.txt").read_text()
        for flag in flags:
            if not re.search(r"(?<![\w-])" + re.escape(flag) + r"(?![\w-])", help_text):
                fail(f"Installed inStrain {command} lacks {flag}; check version")
    lengths = {}
    current = None
    with open(E["CATALOG_FASTA"]) as f:
        for line in f:
            if line.startswith(">"):
                parts = line[1:].split()
                if not parts or parts[0] in lengths:
                    fail("Empty or duplicate FASTA contig ID")
                current = parts[0]
                lengths[current] = 0
            elif line.strip():
                if current is None:
                    fail("Sequence before FASTA header")
                seq = "".join(line.split()).upper()
                if not re.fullmatch(r"[ACGTRYSWKMBDHVN]+", seq):
                    fail(f"Invalid nucleotide sequence on {current}")
                lengths[current] += len(seq)
    if not lengths or any(v == 0 for v in lengths.values()):
        fail("Empty FASTA or empty contig")
    stb = {}
    with open(E["STB"]) as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) != 2 or not all(parts) or parts[0] in stb:
                fail("STB must be headerless, unique contig<TAB>genome rows")
            stb[parts[0]] = parts[1]
    if set(lengths) != set(stb):
        fail(
            f"FASTA/STB contig mismatch: {len(set(lengths)-set(stb))} missing from STB, {len(set(stb)-set(lengths))} extra in STB"
        )
    n = len(set(stb.values()))
    if int(E["EXPECTED_GENOMES"]) and n != int(E["EXPECTED_GENOMES"]):
        fail(f'Catalog contains {n} genomes; EXPECTED_GENOMES={E["EXPECTED_GENOMES"]}')
    rows, seen = [], set()
    for bam in sorted(Path(E["BAM_DIR"]).resolve().rglob("*.bam")):
        sample = bam.name[:-4]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample) or sample in seen:
            fail(f"Unsafe or duplicate sample basename: {sample}")
        if any(c in str(bam) for c in "\t\r\n"):
            fail("BAM path contains TSV control characters")
        seen.add(sample)
        rows.append(
            {
                "sample": sample,
                "bam": str(bam),
                "profile": str(root() / "01_profiles" / (sample + ".IS")),
            }
        )
    if not rows:
        fail("No BAMs found")
    expected = int(E["EXPECTED_SAMPLES"])
    if expected and len(rows) != expected:
        print(f"WARNING: found {len(rows)} BAMs; expected {expected}", file=sys.stderr)
    # Matching gene naming/coordinates requires Prodigal headers; basic validation here.
    if E["GENE_FILE"]:
        genes = set()
        with open(E["GENE_FILE"]) as f:
            for line in f:
                if line.startswith(">"):
                    parts = line[1:].strip().split(" # ")
                    gene = parts[0].split()[0]
                    contig = gene.rsplit("_", 1)[0]
                    if gene in genes or contig not in lengths or len(parts) < 4:
                        fail(
                            f"Gene headers must be unique matching Prodigal headers: {gene}"
                        )
                    start, end, strand = map(int, parts[1:4])
                    if not (1 <= start <= end <= lengths[contig] and strand in (-1, 1)):
                        fail(f"Invalid gene coordinates: {gene}")
                    genes.add(gene)
        if not genes:
            fail("No genes found")
    reference = {"lengths": lengths, "stb": stb}
    (qc() / "reference_dictionary.json").write_text(
        json.dumps(reference, sort_keys=True)
    )
    settings = {k: E[k] for k in ["MIN_COV", "MIN_READ_ANI", "MIN_FREQ", "FDR"]}
    provenance = {
        "profile_settings": settings,
        "fasta_sha256": file_hash(E["CATALOG_FASTA"]),
        "stb_sha256": file_hash(E["STB"]),
        "gene_sha256": file_hash(E["GENE_FILE"]) if E["GENE_FILE"] else None,
        "gene_path": str(Path(E["GENE_FILE"]).resolve()) if E["GENE_FILE"] else None,
        "version": (root() / "logs/instrain_version.txt").read_text(),
        "pipeline_sha256": file_hash(__file__),
        "shell_sha256": file_hash(
            Path(__file__).with_name("05_profile_populations.sh")
        ),
        "fasta_path": str(Path(E["CATALOG_FASTA"]).resolve()),
        "stb_path": str(Path(E["STB"]).resolve()),
    }
    (qc() / "profile_provenance.json").write_text(
        json.dumps(provenance, indent=2, sort_keys=True)
    )
    (qc() / "run_settings.json").write_text(
        json.dumps(
            {
                k: E[k]
                for k in [
                    "THREADS",
                    "MIN_COV",
                    "MIN_READ_ANI",
                    "MIN_FREQ",
                    "FDR",
                    "MIN_BREADTH",
                    "MIN_CALLABLE_BREADTH",
                    "MIN_SHARED_BREADTH",
                    "RUN_COMPARE",
                ]
            },
            indent=2,
        )
    )
    write_tsv(qc() / "sample_manifest.tsv", ["sample", "bam", "profile"], rows)
    print(f"Validated catalog: {n} MAGs, {len(lengths)} contigs, {len(rows)} samples")


def validate_bam(path):
    header = subprocess.check_output(["samtools", "view", "-H", path], text=True)
    lengths = json.loads((qc() / "reference_dictionary.json").read_text())["lengths"]
    sq, sorted_ok = {}, False
    for line in header.splitlines():
        fields = line.split("\t")
        if fields[0] == "@HD":
            sorted_ok = "SO:coordinate" in fields
        if fields[0] == "@SQ":
            tags = dict(x.split(":", 1) for x in fields[1:] if ":" in x)
            if tags.get("SN") in sq:
                fail(f"Duplicate BAM reference: {path}")
            sq[tags["SN"]] = int(tags["LN"])
    if not sorted_ok:
        fail(f"BAM must declare coordinate sorting; sort it before running: {path}")
    if sq != lengths:
        fail(f"BAM reference names/lengths do not exactly match catalog: {path}")


def signature(bam):
    obj = json.loads((qc() / "profile_provenance.json").read_text())
    s = Path(bam).stat()
    obj["bam"] = {
        "path": str(Path(bam).resolve()),
        "bytes": s.st_size,
        "mtime_ns": s.st_mtime_ns,
    }
    return digest(obj)


def normalize_rows(path, required, key):
    fields, rows = read_tsv(path)
    if not set(required) <= set(fields):
        fail(f"Missing columns {set(required)-set(fields)} in {path}")
    chosen = {}
    for r in rows:
        k = key(r)
        if k in chosen:
            if "mm" not in fields:
                fail(f"Duplicate row without mm levels: {k} in {path}")
            if not math.isfinite(number(r["mm"])) or not math.isfinite(
                number(chosen[k]["mm"])
            ):
                fail(f"Invalid mm level in {path}")
            if number(r["mm"]) == number(chosen[k]["mm"]):
                fail(f"Duplicate mm level: {k} in {path}")
            if number(r["mm"]) < number(chosen[k]["mm"]):
                continue
        chosen[k] = r
    return fields, list(chosen.values())


def summarize():
    ref = json.loads((qc() / "reference_dictionary.json").read_text())
    genomes = sorted(set(ref["stb"].values()))
    raw, retained, eligibility, matrix, counts, sample_counts = [], [], {}, [], {}, []
    for m in manifest():
        _, rows = normalize_rows(
            table(m["profile"], "genome_info.tsv"),
            ["genome", "coverage", "breadth", "breadth_minCov", "nucl_diversity"],
            lambda r: r["genome"],
        )
        by_genome = {r["genome"]: r for r in rows}
        if set(by_genome) - set(genomes):
            fail(f'Unexpected MAG IDs in profile {m["sample"]}')
        mr = {"sample": m["sample"]}
        passed_count = 0
        for g in genomes:
            r = by_genome.get(g, {})
            b, c = number(r.get("breadth")), number(r.get("breadth_minCov"))
            if r:
                fraction(b, "breadth")
                fraction(c, "breadth_minCov")
                if c > b + 1e-8:
                    fail(f'Callable breadth exceeds breadth: {m["sample"]}/{g}')
            passed = b >= float(E["MIN_BREADTH"]) and c >= float(
                E["MIN_CALLABLE_BREADTH"]
            )
            pi = number(r.get("nucl_diversity"))
            usable = passed and math.isfinite(pi)
            eligibility[(m["sample"], g)] = passed
            reason = (
                "pass"
                if passed
                else (
                    "not_reported"
                    if not r
                    else "insufficient_breadth_or_callable_breadth"
                )
            )
            out = {
                "sample": m["sample"],
                "genome": g,
                "coverage": r.get("coverage", "NA"),
                "breadth": r.get("breadth", "NA"),
                "breadth_minCov": r.get("breadth_minCov", "NA"),
                "nucl_diversity": r.get("nucl_diversity", "NA"),
                "coverage_pass": int(passed),
                "diversity_usable": int(usable),
                "qc_reason": reason,
            }
            raw.append(out)
            if passed:
                retained.append(out)
                passed_count += 1
                counts[g] = counts.get(g, 0) + 1
            mr[g] = pi if usable else "NA"
        sample_counts.append(
            {
                "sample": m["sample"],
                "reported_MAGs": len(rows),
                "qualifying_MAGs": passed_count,
            }
        )
        matrix.append(mr)
    fields = [
        "sample",
        "genome",
        "coverage",
        "breadth",
        "breadth_minCov",
        "nucl_diversity",
        "coverage_pass",
        "diversity_usable",
        "qc_reason",
    ]
    write_tsv(qc() / "genome_qc_all.tsv", fields, raw)
    write_tsv(qc() / "genome_qc_retained.tsv", fields, retained)
    write_tsv(qc() / "nucleotide_diversity_filtered.tsv", ["sample"] + genomes, matrix)
    write_tsv(
        qc() / "sample_coverage_summary.tsv",
        ["sample", "reported_MAGs", "qualifying_MAGs"],
        sample_counts,
    )
    write_tsv(
        qc() / "MAG_sample_counts.tsv",
        ["genome", "qualifying_samples", "eligible_for_pairwise"],
        [
            {
                "genome": g,
                "qualifying_samples": counts.get(g, 0),
                "eligible_for_pairwise": int(counts.get(g, 0) >= 2),
            }
            for g in genomes
        ],
    )
    profiles = [
        m["profile"]
        for m in manifest()
        if any(eligibility[(m["sample"], g)] and counts.get(g, 0) >= 2 for g in genomes)
    ]
    (qc() / "comparison_profiles.txt").write_text("".join(p + "\n" for p in profiles))
    print(
        f"Coverage QC: retained {len(retained)} MAG/sample combinations; {len(profiles)} profiles eligible for comparison"
    )


def compare_signature():
    profiles = (qc() / "comparison_profiles.txt").read_text().splitlines()
    return digest(
        {
            "profiles": [
                (p, (Path(p) / ".pipeline_complete.sha256").read_text())
                for p in profiles
            ],
            "compare_mode": E["INSTRAIN_COMPARE_MODE"],
            "settings": {
                k: E[k]
                for k in [
                    "MIN_COV",
                    "MIN_FREQ",
                    "FDR",
                    "MIN_BREADTH",
                    "MIN_CALLABLE_BREADTH",
                    "MIN_SHARED_BREADTH",
                ]
            },
        }
    )


def filter_compare(directory):
    fields, rows = normalize_rows(
        table(directory, "genomeWide_compare.tsv"),
        ["genome", "name1", "name2", "compared_bases_count", "popANI", "conANI"],
        lambda r: (r["genome"], r["name1"], r["name2"]),
    )
    ref = json.loads((qc() / "reference_dictionary.json").read_text())
    lengths = {}
    for contig, g in ref["stb"].items():
        lengths[g] = lengths.get(g, 0) + ref["lengths"][contig]
    aliases = {}
    for m in manifest():
        for alias in [
            m["sample"],
            m["sample"] + ".IS",
            m["sample"] + ".bam",
            m["profile"],
            m["bam"],
        ]:
            if alias in aliases and aliases[alias] != m["sample"]:
                fail(f"Ambiguous comparison sample alias {alias}")
            aliases[alias] = m["sample"]

    def resolve(name):
        found = aliases.get(name) or aliases.get(Path(name).name)
        if found is None:
            fail(
                f"Unknown comparison profile name {name!r}; no silent sample-ID guessing is allowed"
            )
        return found

    _, qc_rows = read_tsv(qc() / "genome_qc_all.tsv")
    eligible = {(r["sample"], r["genome"]): r["coverage_pass"] == "1" for r in qc_rows}
    annotated, retained = [], []
    for r in rows:
        g = r["genome"]
        if g not in lengths:
            fail(f"Unknown compared genome {g}")
        s1, s2 = resolve(r["name1"]), resolve(r["name2"])
        shared = number(r["compared_bases_count"]) / lengths[g]
        fraction(shared, "shared_callable_breadth")
        # Recompute using full reference MAG length to avoid version-dependent column naming.
        passed = (
            s1 != s2
            and eligible[(s1, g)]
            and eligible[(s2, g)]
            and shared >= float(E["MIN_SHARED_BREADTH"])
            and math.isfinite(number(r["popANI"]))
            and math.isfinite(number(r["conANI"]))
        )
        out = dict(
            r,
            sample1=s1,
            sample2=s2,
            shared_callable_breadth=shared,
            pair_qc_pass=int(passed),
        )
        annotated.append(out)
        if passed:
            retained.append(out)
    new_fields = fields + [
        "sample1",
        "sample2",
        "shared_callable_breadth",
        "pair_qc_pass",
    ]
    write_tsv(qc() / "comparisons_qc_all.tsv", new_fields, annotated)
    write_tsv(qc() / "comparisons_retained.tsv", new_fields, retained)
    print(f"Pairwise QC: retained {len(retained)} of {len(rows)} comparisons")


def build_parser():
    import argparse
    parser = argparse.ArgumentParser(description="Validate and summarize the inStrain workflow.")
    parser.add_argument("--catalog-fasta", required=True, help='Catalog fasta')
    parser.add_argument("--stb", required=True, help='Stb')
    parser.add_argument("--bam-dir", required=True, help='Bam dir')
    parser.add_argument("--output-dir", required=True, help='Out root')
    parser.add_argument("--threads", default='16', help='Threads')
    parser.add_argument("--min-cov", default='5', help='Min cov')
    parser.add_argument("--min-read-ani", default='0.95', help='Min read ani')
    parser.add_argument("--min-freq", default='0.05', help='Min freq')
    parser.add_argument("--fdr", default='1e-6', help='Fdr')
    parser.add_argument("--min-breadth", default='0.60', help='Min breadth')
    parser.add_argument("--min-callable-breadth", default='0.50', help='Min callable breadth')
    parser.add_argument("--min-shared-breadth", default='0.50', help='Min shared breadth')
    parser.add_argument("--expected-genomes", default='375', help='Expected genomes')
    parser.add_argument("--expected-samples", default='37', help='Expected samples')
    parser.add_argument("--run-compare", default='1', help='Run compare')
    parser.add_argument("--gene-file", default='', help='Gene file')
    parser.add_argument("--compare-mode", choices=["legacy", "database"], default="legacy", help="inStrain comparison mode detected by the driver.")
    actions = parser.add_subparsers(dest="action", required=True)
    for action in ["preflight", "summarize", "compare_signature"]:
        actions.add_parser(action)
    for action in ["bam", "signature", "filter_compare"]:
        sub = actions.add_parser(action)
        sub.add_argument("path", help="BAM, profile, or comparison path for this action.")
    sub = actions.add_parser("table")
    sub.add_argument("path")
    sub.add_argument("name")
    return parser


def main():
    args = build_parser().parse_args()
    global E
    E = {
        'CATALOG_FASTA': str(args.catalog_fasta),
        'STB': str(args.stb),
        'BAM_DIR': str(args.bam_dir),
        'OUT_ROOT': str(args.output_dir),
        'THREADS': str(args.threads),
        'MIN_COV': str(args.min_cov),
        'MIN_READ_ANI': str(args.min_read_ani),
        'MIN_FREQ': str(args.min_freq),
        'FDR': str(args.fdr),
        'MIN_BREADTH': str(args.min_breadth),
        'MIN_CALLABLE_BREADTH': str(args.min_callable_breadth),
        'MIN_SHARED_BREADTH': str(args.min_shared_breadth),
        'EXPECTED_GENOMES': str(args.expected_genomes),
        'EXPECTED_SAMPLES': str(args.expected_samples),
        'RUN_COMPARE': str(args.run_compare),
        'GENE_FILE': str(args.gene_file),
        "INSTRAIN_COMPARE_MODE": args.compare_mode,
    }
    action = args.action
    if action == "preflight":
        preflight()
    elif action == "bam":
        validate_bam(args.path)
    elif action == "signature":
        print(signature(args.path))
    elif action == "table":
        print(table(args.path, args.name))
    elif action == "summarize":
        summarize()
    elif action == "compare_signature":
        print(compare_signature())
    elif action == "filter_compare":
        filter_compare(args.path)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
