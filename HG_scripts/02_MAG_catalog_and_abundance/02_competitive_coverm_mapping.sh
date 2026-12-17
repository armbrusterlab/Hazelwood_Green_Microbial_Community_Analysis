#!/usr/bin/env bash
# Map one sample's paired reads against the representative MAG catalog.
# Usage: bash 02_competitive_coverm_mapping.sh --read1 /path/to/R1.fastq.gz \
#     --read2 /path/to/R2.fastq.gz --representatives-dir /path/to/fastas \
#     --output /path/to/coverage.tsv --sample-id SAMPLE --work-dir /path/to/work
# Requirements: Bash, CoverM and minimap2 on PATH.
set -euo pipefail

r1=
r2=
repdir=
out=
sid=
WORK_ROOT=
THREADS=24

usage() {
    echo 'Usage: bash 02_competitive_coverm_mapping.sh --read1 /path/to/R1.fastq.gz --read2 /path/to/R2.fastq.gz --representatives-dir /path/to/fastas --output /path/to/coverage.tsv --sample-id SAMPLE --work-dir /path/to/work [--threads 24]'
}

while (( $# )); do
    case "$1" in
        -h|--help)
            usage
            exit 0
            ;;
        --read1)
            [[ $# -ge 2 && "$2" != --* ]] || {
                echo "Missing value for $1" >&2
                exit 2
            }
            r1="$2"
            shift 2
            ;;
        --read2)
            [[ $# -ge 2 && "$2" != --* ]] || {
                echo "Missing value for $1" >&2
                exit 2
            }
            r2="$2"
            shift 2
            ;;
        --representatives-dir)
            [[ $# -ge 2 && "$2" != --* ]] || {
                echo "Missing value for $1" >&2
                exit 2
            }
            repdir="$2"
            shift 2
            ;;
        --output)
            [[ $# -ge 2 && "$2" != --* ]] || {
                echo "Missing value for $1" >&2
                exit 2
            }
            out="$2"
            shift 2
            ;;
        --sample-id)
            [[ $# -ge 2 && "$2" != --* ]] || {
                echo "Missing value for $1" >&2
                exit 2
            }
            sid="$2"
            shift 2
            ;;
        --work-dir)
            [[ $# -ge 2 && "$2" != --* ]] || {
                echo "Missing value for $1" >&2
                exit 2
            }
            WORK_ROOT="$2"
            shift 2
            ;;
        --threads)
            [[ $# -ge 2 && "$2" != --* ]] || {
                echo "Missing value for $1" >&2
                exit 2
            }
            THREADS="$2"
            shift 2
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 2
            ;;
    esac
done

: "${r1:?Provide --read1}" \
  "${r2:?Provide --read2}" \
  "${repdir:?Provide --representatives-dir}" \
  "${out:?Provide --output}" \
  "${sid:?Provide --sample-id}" \
  "${WORK_ROOT:?Provide --work-dir}"

READ_IDENTITY=95
READ_ALIGNED_PERCENT=75
# Keep all breadth measurements here; the matrix script applies the presence cutoff.
COVERM_MIN_COVERED_FRACTION=0

mkdir -p "$WORK_ROOT/04_coverm_logs" "$WORK_ROOT/04_coverm_bam/$sid"
bam_args=(--bam-file-cache-directory "$WORK_ROOT/04_coverm_bam/$sid")

coverm genome --coupled "$r1" "$r2" \
    --genome-fasta-directory "$repdir" --genome-fasta-extension fna \
    --mapper minimap2-sr --min-read-percent-identity "$READ_IDENTITY" \
    --min-read-aligned-percent "$READ_ALIGNED_PERCENT" \
    --min-covered-fraction "$COVERM_MIN_COVERED_FRACTION" \
    --methods mean trimmed_mean covered_fraction relative_abundance count \
    "${bam_args[@]}" --threads "$THREADS" --output-file "${out}.partial" \
    > "$WORK_ROOT/04_coverm_logs/${sid}.stdout.log" \
    2> "$WORK_ROOT/04_coverm_logs/${sid}.stderr.log"

# Move the result into place only after CoverM has written a nonempty table.
test -s "${out}.partial"
mv "${out}.partial" "$out"
