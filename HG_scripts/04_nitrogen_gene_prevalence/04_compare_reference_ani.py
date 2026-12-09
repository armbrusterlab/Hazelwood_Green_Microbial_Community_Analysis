#!/usr/bin/env python3
"""Select ranked candidate assemblies and compare their nucleotide genomes to a
    representative MAG with skani, writing ANI, aligned fractions and reference
    provenance.

Usage:
    python3 04_compare_reference_ani.py \
        --mag /path/to/mag.fna \
        --candidates /path/to/candidates.tsv \
        --out /path/to/output

Requirements:
    skani; representative nucleotide FASTA, candidate assembly TSV from
    retrieve_candidate_assemblies.py or --assembly accession, and reference FASTAs. NCBI
    network access is used for missing references unless --no-download; local genomes
    may be supplied with --genome-dir.
"""

import argparse
import sys
import os
from pathlib import Path

def build_parser():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--mag",
        type=Path,
        help="Representative MAG nucleotide FASTA, optionally gzipped",
    )
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--candidates",
        type=Path,
        help="Ranked candidate-assembly TSV from protein-hit tracing.",
    )
    selection.add_argument(
        "--assembly", help="Compare directly to this versioned assembly accession"
    )
    parser.add_argument(
        "--spc0223",
        action="store_true",
        help="Use the supplied SPC0223 MAG, candidates, and output paths",
    )
    parser.add_argument(
        "--top",
        type=int,
        default=5,
        help="Number of ranked candidates to compare (default: 5)",
    )
    parser.add_argument("--out", type=Path, help="Directory for generated results.")
    parser.add_argument(
        "--genome-dir",
        type=Path,
        help="Folder with already downloaded candidate genomes",
    )
    parser.add_argument(
        "--reference",
        type=Path,
        help="Existing reference FASTA, or .gz destination if not yet downloaded",
    )
    parser.add_argument(
        "--reference-url",
        help="Exact NCBI genomic.fna.gz URL; used only if reference is missing",
    )
    parser.add_argument(
        "--no-download",
        action="store_true",
        help="Fail or record missing references instead of downloading them.",
    )
    parser.add_argument(
        "--email",
        default=os.environ.get("NCBI_EMAIL", ""),
        help="Email supplied with NCBI requests.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=8,
        help="Number of threads passed to the external search tool.",
    )
    parser.add_argument(
        "--skani", default="skani", help="Executable name or absolute path"
    )
    parser.add_argument("--spc0223-dir", type=Path, help="SPC0223 pilot directory; required with --spc0223.")
    parser.add_argument("--spc0223-mag", type=Path, help="SPC0223 MAG FASTA; required with --spc0223 when --mag is omitted.")
    return parser

if __name__ == "__main__" and any(flag in sys.argv[1:] for flag in ("--help", "-h")):
    build_parser().parse_args()




# Configuration: external resources, inputs and outputs.


# Input/reference/cache/output paths retain their original command-line overrides.


import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET


def log(text):
    print(text, file=sys.stderr, flush=True)


def table(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_table(path, rows, fields):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


def top_candidates(path, limit):
    rows = table(path)
    if not rows:
        raise ValueError("Candidates table is empty")
    if "assembly_accession" not in rows[0]:
        raise ValueError("Candidates table needs assembly_accession")
    if "rank" in rows[0]:
        for row in rows:
            if not row["rank"].isdigit() or int(row["rank"]) < 1:
                raise ValueError("All rank values must be positive integers")
        ranks = [int(row["rank"]) for row in rows]
        if len(set(ranks)) != len(ranks):
            raise ValueError("Candidate rank values must be unique")
        selected = sorted(rows, key=lambda row: int(row["rank"]))[:limit]
    else:
        if "supporting_query_proteins" not in rows[0]:
            raise ValueError("Candidates table needs rank or supporting_query_proteins")

        def score(row):
            values = [
                float(row["supporting_query_proteins"]),
                float(row.get("fractional_support") or 0),
            ]
            if any(not math.isfinite(v) or v < 0 for v in values):
                raise ValueError(
                    "Candidate support values must be finite and nonnegative"
                )
            return (-values[0], -values[1], row["assembly_accession"])

        selected = sorted(rows, key=score)[:limit]
    accessions = [row["assembly_accession"] for row in selected]
    if len(set(accessions)) != len(accessions):
        raise ValueError("Selected candidate assembly accessions must be unique")
    if any(not re.fullmatch(r"GC[AF]_\d+\.\d+", accession) for accession in accessions):
        raise ValueError("Selected assemblies need versioned GCA/GCF accessions")
    return selected


def request_xml(endpoint, params, email, cache):
    digest = hashlib.sha256(
        json.dumps([endpoint, params], sort_keys=True).encode()
    ).hexdigest()
    path = cache / (digest + ".xml")
    if path.exists():
        return ET.fromstring(path.read_bytes())
    params = dict(params, tool="spraynpray_top_hit_ani")
    if email:
        params["email"] = email
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
        + endpoint
        + "?"
        + urllib.parse.urlencode(params)
    )
    for attempt in range(5):
        try:
            time.sleep(0.36)
            with urllib.request.urlopen(url, timeout=90) as response:
                content = response.read()
            root = ET.fromstring(content)
            if root.find(".//ERROR") is not None:
                raise ValueError("NCBI API error")
            temporary = path.with_suffix(".part")
            temporary.write_bytes(content)
            temporary.replace(path)
            return root
        except Exception:
            if attempt == 4:
                raise RuntimeError(
                    "NCBI metadata retrieval failed; provide --reference or retry"
                ) from None
            time.sleep(min(20, 2 ** (attempt + 1)))


def find_reference(accession, args):
    if args.reference and args.reference.is_file():
        return args.reference.resolve(), "explicit_reference"
    # An explicit missing path is the download destination; do not substitute
    # an arbitrary reference from a different folder.
    directories = (
        []
        if args.reference
        else ([args.genome_dir] if args.genome_dir else [])
        + ([args.candidates.parent / "genomes"] if args.candidates else [])
        + [args.out / "genomes"]
    )
    for directory in directories:
        if not directory.is_dir():
            continue
        allowed = [".fna", ".fasta", ".fa", ".fna.gz", ".fasta.gz", ".fa.gz"]
        exact = [directory / (accession + suffix) for suffix in allowed]
        found = [p for p in exact if p.is_file()]
        if found:
            return found[0].resolve(), "existing_genome"
        found = sorted(
            p
            for p in directory.glob(accession + "_*")
            if p.is_file() and any(p.name.endswith(s) for s in allowed)
        )
        if len(found) > 1:
            raise ValueError("Several genome files match; select one with --reference")
        if found:
            return found[0].resolve(), "existing_genome"
    if args.no_download:
        raise ValueError(
            "Reference genome not found and --no-download is set. Provide an existing nucleotide FASTA with --reference."
        )
    log("Downloading selected assembly: " + accession)
    if args.reference_url:
        url = args.reference_url
        parsed = urllib.parse.urlsplit(url)
        basename = Path(parsed.path).name
        if (
            parsed.scheme != "https"
            or parsed.hostname != "ftp.ncbi.nlm.nih.gov"
            or not basename.startswith(accession + "_")
            or not basename.endswith("_genomic.fna.gz")
        ):
            raise ValueError(
                "--reference-url must be the selected assembly genomic.fna.gz HTTPS URL at ftp.ncbi.nlm.nih.gov"
            )
    else:
        url = lookup_genome_url(accession, args)
    download_dir = args.genome_dir or (
        args.candidates.parent / "genomes" if args.candidates else args.out / "genomes"
    )
    dest = (
        args.reference.resolve()
        if args.reference
        else download_dir / (accession + ".fna.gz")
    )
    if dest.suffix != ".gz":
        raise ValueError("A downloaded --reference destination must end in .gz")
    if dest.exists():
        raise ValueError(
            "Download destination exists but is not a usable file: " + str(dest)
        )
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(".gz.part")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=180) as response, part.open(
                "wb"
            ) as output:
                shutil.copyfileobj(response, output)
            fasta_stats(part, compressed=True)
            part.replace(dest)
            return dest.resolve(), "ncbi_download"
        except Exception:
            part.unlink(missing_ok=True)
            if attempt == 4:
                raise RuntimeError(
                    "Genome download failed; provide --reference or retry"
                ) from None
            time.sleep(min(20, 2 ** (attempt + 1)))


def lookup_genome_url(accession, args):
    cache = args.out / "cache"
    cache.mkdir(exist_ok=True)
    search = request_xml(
        "esearch.fcgi",
        {"db": "assembly", "term": f"{accession}[Assembly Accession]", "retmax": 10},
        args.email,
        cache,
    )
    ids = [e.text for e in search.findall("./IdList/Id")]
    if not ids:
        raise ValueError("Selected assembly not found at NCBI")
    summary = request_xml(
        "esummary.fcgi", {"db": "assembly", "id": ",".join(ids)}, args.email, cache
    )
    doc = next(
        (
            d
            for d in summary.findall(".//DocumentSummary")
            if accession
            in [
                d.findtext("AssemblyAccession"),
                d.findtext("Synonym/Genbank"),
                d.findtext("Synonym/RefSeq"),
            ]
        ),
        None,
    )
    if doc is None:
        raise ValueError("No exact assembly match returned by NCBI")
    field = "FtpPath_GenBank" if accession.startswith("GCA_") else "FtpPath_RefSeq"
    directory = (doc.findtext(field) or "").replace("ftp://", "https://", 1).rstrip("/")
    if not directory:
        raise ValueError(
            "Selected assembly has no genome download path; provide --reference"
        )
    return directory + "/" + directory.rsplit("/", 1)[-1] + "_genomic.fna.gz"


def fasta_stats(path, compressed=None):
    opener = (
        gzip.open
        if (path.suffix == ".gz" if compressed is None else compressed)
        else open
    )
    bases = contigs = 0
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                contigs += 1
            else:
                if contigs == 0 or re.search(
                    r"[^ACGTRYSWKMBDHVNacgtryswkmbdhvn]", line
                ):
                    raise ValueError("Input must be nucleotide FASTA: " + str(path))
                bases += len(line)
    if not bases or not contigs:
        raise ValueError("Empty genome FASTA: " + str(path))
    return bases, contigs


def empty_metrics():
    return {
        "status": "no_reportable_match",
        "ANI_percent": "",
        "AF_MAG": "",
        "AF_reference": "",
        "AF_MAG_percent": "",
        "AF_reference_percent": "",
    }


def parse_skani(path, references):
    rows = table(path)
    expected = {str(reference.resolve()) for reference in references}
    metrics = {reference: empty_metrics() for reference in expected}
    seen = set()
    for row in rows:
        reference = str(Path(row["Ref_file"]).resolve())
        if reference not in expected:
            raise ValueError(
                "skani reported an unexpected reference: " + row["Ref_file"]
            )
        if reference in seen:
            raise ValueError(
                "skani reported a reference more than once: " + row["Ref_file"]
            )
        seen.add(reference)
        # skani AF columns use percentage units (e.g. 93.95, not 0.9395).
        ani = float(row["ANI"])
        afq = float(row["Align_fraction_query"])
        afr = float(row["Align_fraction_ref"])
        if any(not math.isfinite(v) or not 0 <= v <= 100 for v in (ani, afq, afr)):
            raise ValueError("Invalid ANI/AF values in skani output")
        metrics[reference] = {
            "status": "ok",
            "ANI_percent": ani,
            "AF_MAG": afq / 100,
            "AF_reference": afr / 100,
            "AF_MAG_percent": afq,
            "AF_reference_percent": afr,
        }
    return metrics


def main():
    parser = build_parser()
    args = parser.parse_args()
    if args.spc0223 and (not args.spc0223_dir or not (args.mag or args.spc0223_mag)):
        parser.error("--spc0223 requires --spc0223-dir and either --mag or --spc0223-mag")
    if args.spc0223:
        root = args.spc0223_dir
        if not args.mag:
            args.mag = args.spc0223_mag
        if not args.out:
            args.out = root / "ani_top_candidate"
        if not args.candidates and not args.assembly:
            args.candidates = (
                root / "chloroflexota_assembly_candidates/assembly_candidates.tsv"
            )
        if not args.reference and not args.genome_dir:
            args.genome_dir = root / "chloroflexota_assembly_candidates/genomes"
    if not args.mag or not args.out or not (args.candidates or args.assembly):
        parser.error(
            "Provide --mag, --out, and either --candidates or --assembly (or use --spc0223)"
        )
    if args.threads < 1 or args.top < 1:
        parser.error("--threads and --top must be positive")
    executable = shutil.which(args.skani)
    if not executable:
        raise ValueError(
            "skani is not installed; run: conda install -c conda-forge -c bioconda skani"
        )
    candidates = (
        top_candidates(args.candidates, args.top)
        if args.candidates
        else [{"assembly_accession": args.assembly}]
    )
    if not re.fullmatch(r"GC[AF]_\d+\.\d+", candidates[0]["assembly_accession"]):
        parser.error("--assembly needs a versioned GCA/GCF accession")
    if len(candidates) > 1 and (args.reference or args.reference_url):
        parser.error(
            "--reference and --reference-url can only be used for one selected assembly (use --top 1)"
        )
    mag = args.mag.resolve()
    query_bases, query_contigs = fasta_stats(mag)
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    # Prevent a failed reference lookup or rerun from retaining old success metrics.
    for name in [
        "skani_raw.tsv",
        "skani.log",
        "ani_metrics.tsv",
        "run_info.json",
        "top_candidate.tsv",
    ]:
        (args.out / name).unlink(missing_ok=True)
    write_table(args.out / "top_candidates.tsv", candidates, list(candidates[0]))
    references = []
    for candidate in candidates:
        accession = candidate["assembly_accession"]
        reference, source = find_reference(accession, args)
        ref_bases, ref_contigs = fasta_stats(reference)
        references.append(
            {
                "candidate": candidate,
                "path": reference,
                "source": source,
                "bases": ref_bases,
                "contigs": ref_contigs,
            }
        )
        log("Candidate " + accession + ": " + str(reference))
    raw = args.out / "skani_raw.tsv"
    command = [
        executable,
        "dist",
        "-q",
        str(mag),
        "-r",
        *[str(item["path"]) for item in references],
        "-t",
        str(args.threads),
        "-o",
        str(raw),
    ]
    version = subprocess.run(
        [executable, "--version"], text=True, capture_output=True, check=True
    ).stdout.strip()
    with (args.out / "skani.log").open("w") as handle:
        process = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT)
    if process.returncode != 0:
        raise RuntimeError("skani failed; inspect skani.log")
    if not raw.exists():
        raise RuntimeError("skani produced no output file; inspect skani.log")
    parsed = parse_skani(raw, [item["path"] for item in references])
    metric_rows = []
    for item in references:
        candidate = item["candidate"]
        metrics = parsed[str(item["path"].resolve())]
        row = {
            "MAG": mag.name,
            "spraynpray_rank": candidate.get("rank", ""),
            "assembly_accession": candidate["assembly_accession"],
            "organism_labels": candidate.get("organism_labels", ""),
            "spraynpray_supporting_query_proteins": candidate.get(
                "supporting_query_proteins", ""
            ),
            "spraynpray_selected_hit_query_proteins": candidate.get(
                "selected_hit_query_proteins", ""
            ),
            "spraynpray_exclusive_query_proteins": candidate.get(
                "exclusive_query_proteins", ""
            ),
            "spraynpray_fractional_support": candidate.get("fractional_support", ""),
            "spraynpray_median_selected_hit_pident": candidate.get(
                "median_selected_hit_pident", ""
            ),
            **metrics,
            "MAG_bases": query_bases,
            "MAG_contigs": query_contigs,
            "reference_bases": item["bases"],
            "reference_contigs": item["contigs"],
            "skani_version": version,
            "MAG_path": str(mag),
            "reference_path": str(item["path"]),
        }
        metric_rows.append(row)
        if metrics["status"] == "ok":
            log(
                f"{candidate['assembly_accession']}: ANI {metrics['ANI_percent']:.3f}%; "
                f"MAG aligned {metrics['AF_MAG_percent']:.3f}%; reference aligned {metrics['AF_reference_percent']:.3f}%"
            )
        else:
            log(
                candidate["assembly_accession"]
                + ": no reportable match under skani default settings"
            )
    write_table(args.out / "ani_metrics.tsv", metric_rows, list(metric_rows[0]))
    info = {
        "command": command,
        "references": [
            {
                "assembly_accession": item["candidate"]["assembly_accession"],
                "path": str(item["path"]),
                "source": item["source"],
            }
            for item in references
        ],
        "selected_candidates": candidates,
        "metrics": metric_rows,
        "note": "No automatic species assignment. AF_MAG and AF_reference are fractions; columns ending in percent use percent units.",
    }
    (args.out / "run_info.json").write_text(json.dumps(info, indent=2) + "\n")
    log("Saved: " + str(args.out / "ani_metrics.tsv"))


if __name__ == "__main__":
    try:
        main()
    except (Exception, KeyboardInterrupt) as exc:
        log(
            "Stopped: "
            + (
                str(exc)
                if isinstance(exc, (ValueError, RuntimeError))
                else type(exc).__name__
            )
        )
        sys.exit(1)
