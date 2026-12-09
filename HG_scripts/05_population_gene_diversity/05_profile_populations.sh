#!/usr/bin/env bash

# Configuration: original resource and input/output paths.
# Purpose:
#     Validate competitive-mapping BAMs and reference inputs, profile populations with
#     inStrain, compare profiles, and write breadth-filtered population/comparison
#     summaries with QC provenance.
#
# Usage:
#     bash 05_profile_populations.sh --catalog-fasta /path/to/reference.fasta \
#         --stb /path/to/reference.stb --bam-dir /path/to/bams \
#         --output-dir /path/to/output
#
# Requirements:
#     Bash, Python, SAMtools, inStrain and its dependencies, flock, local
#     05_instrain_qc.py; combined reference FASTA, scaffold-to-bin STB, sorted/indexed
#     sample BAMs. Legacy inStrain compatibility checks in the script additionally
#     require pandas below 2.

# Existing environment-variable overrides remain unchanged.
# Competitive mapping/BAM generation: ../02_mag_recovery_and_classification/04_global_catalog_and_mapping.sh.

# Requires Bash >=4, Python >=3.8, samtools, inStrain, and flock (Linux).
set -Eeuo pipefail
trap 'echo "ERROR: line $LINENO: $BASH_COMMAND" >&2' ERR

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
HELPER="$SCRIPT_DIR/05_instrain_qc.py"

# Command-line flags override the existing optional environment defaults.
THREADS="${THREADS:-16}"
CATALOG_FASTA="${CATALOG_FASTA:-}"
STB="${STB:-}"
BAM_DIR="${BAM_DIR:-}"
# New folder intentionally avoids mixing old, untracked runs with this workflow.
OUT_ROOT="${OUT_ROOT:-}"
MIN_COV="${MIN_COV:-5}"
MIN_READ_ANI="${MIN_READ_ANI:-0.95}"
MIN_FREQ="${MIN_FREQ:-0.05}"
FDR="${FDR:-1e-6}"
MIN_BREADTH="${MIN_BREADTH:-0.60}"
MIN_CALLABLE_BREADTH="${MIN_CALLABLE_BREADTH:-0.50}"
MIN_SHARED_BREADTH="${MIN_SHARED_BREADTH:-0.50}"
EXPECTED_GENOMES="${EXPECTED_GENOMES:-375}" # Set 0 to accept any catalog size.
EXPECTED_SAMPLES="${EXPECTED_SAMPLES:-37}" # Warning only if count differs.
RUN_COMPARE="${RUN_COMPARE:-1}"
GENE_FILE="${GENE_FILE:-}" # Optional matching Prodigal nucleotide genes .fna.

usage() {
    cat <<'HELP'
Usage: bash 05_profile_populations.sh --catalog-fasta /path/to/reference.fasta --stb /path/to/reference.stb --bam-dir /path/to/bams --output-dir /path/to/output [options]

Required paths: --catalog-fasta, --stb, --bam-dir, --output-dir
Options: --threads, --min-cov, --min-read-ani, --min-freq, --fdr,
         --min-breadth, --min-callable-breadth, --min-shared-breadth,
         --expected-genomes, --expected-samples, --run-compare (0 or 1),
         --gene-file /path/to/genes.fna
Defaults retain the original workflow thresholds. Tools must be on PATH.
HELP
}
while (( $# )); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --catalog-fasta) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; CATALOG_FASTA="$2"; shift 2 ;;
        --stb) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; STB="$2"; shift 2 ;;
        --bam-dir) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; BAM_DIR="$2"; shift 2 ;;
        --output-dir) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; OUT_ROOT="$2"; shift 2 ;;
        --threads) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; THREADS="$2"; shift 2 ;;
        --min-cov) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; MIN_COV="$2"; shift 2 ;;
        --min-read-ani) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; MIN_READ_ANI="$2"; shift 2 ;;
        --min-freq) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; MIN_FREQ="$2"; shift 2 ;;
        --fdr) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; FDR="$2"; shift 2 ;;
        --min-breadth) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; MIN_BREADTH="$2"; shift 2 ;;
        --min-callable-breadth) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; MIN_CALLABLE_BREADTH="$2"; shift 2 ;;
        --min-shared-breadth) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; MIN_SHARED_BREADTH="$2"; shift 2 ;;
        --expected-genomes) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; EXPECTED_GENOMES="$2"; shift 2 ;;
        --expected-samples) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; EXPECTED_SAMPLES="$2"; shift 2 ;;
        --run-compare) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; RUN_COMPARE="$2"; shift 2 ;;
        --gene-file) [[ $# -ge 2 && "$2" != --* ]] || { echo "Missing value for $1" >&2; exit 2; }; GENE_FILE="$2"; shift 2 ;;
        *) echo "Unknown argument: $1" >&2; usage >&2; exit 2 ;;
    esac
done
: "${CATALOG_FASTA:?Provide --catalog-fasta}" "${STB:?Provide --stb}" "${BAM_DIR:?Provide --bam-dir}" "${OUT_ROOT:?Provide --output-dir}"

die() {
    echo "ERROR: $*" >&2
    exit 1
}
[[ ${BASH_VERSINFO[0]} -ge 4 ]] || die "Bash >=4 required."
for TOOL in inStrain samtools python3 flock; do
    command -v "$TOOL" >/dev/null || die "Missing executable: $TOOL"
done
[[ -r "$HELPER" ]] || die "Keep 05_instrain_qc.py beside this script."
[[ -r "$CATALOG_FASTA" && -s "$CATALOG_FASTA" ]] || die "Missing/empty FASTA: $CATALOG_FASTA"
[[ -r "$STB" && -s "$STB" ]] || die "Missing/empty STB: $STB"
[[ -d "$BAM_DIR" ]] || die "Missing BAM directory: $BAM_DIR"
[[ -z "$GENE_FILE" || -s "$GENE_FILE" ]] || die "Missing gene file: $GENE_FILE"
[[ "$RUN_COMPARE" =~ ^[01]$ ]] || die "RUN_COMPARE must be 0 or 1."

mkdir -p "$OUT_ROOT"
OUT_ROOT="$(cd -- "$OUT_ROOT" && pwd)"
exec 9>"$OUT_ROOT/.pipeline.lock"
flock -n 9 || die "Another run is using $OUT_ROOT"
PROFILE_DIR="$OUT_ROOT/01_profiles"
COMPARE_DIR="$OUT_ROOT/02_compare"
QC_DIR="$OUT_ROOT/03_qc"
LOG_DIR="$OUT_ROOT/logs"
mkdir -p "$PROFILE_DIR" "$COMPARE_DIR" "$QC_DIR" "$LOG_DIR"

export THREADS CATALOG_FASTA STB BAM_DIR OUT_ROOT MIN_COV MIN_READ_ANI MIN_FREQ FDR
export MIN_BREADTH MIN_CALLABLE_BREADTH MIN_SHARED_BREADTH EXPECTED_GENOMES EXPECTED_SAMPLES GENE_FILE
export RUN_COMPARE
inStrain profile -h >"$LOG_DIR/profile_help.txt" 2>&1
inStrain compare -h >"$LOG_DIR/compare_help.txt" 2>&1
# Older compare commands need a separate genome_wide step and use -s for
# scaffold selection, not the scaffold-to-bin mapping.
INSTRAIN_COMPARE_MODE=legacy
if [[ "$(<"$LOG_DIR/compare_help.txt")" == *--database_mode* ]]; then
    INSTRAIN_COMPARE_MODE=database
elif [[ "$RUN_COMPARE" == 1 ]]; then
    inStrain genome_wide -h >"$LOG_DIR/genome_wide_help.txt" 2>&1
fi
export INSTRAIN_COMPARE_MODE
if [[ "$INSTRAIN_COMPARE_MODE" == legacy ]]; then
    python3 -c 'import pandas as pd; import sys; sys.exit(0 if hasattr(pd.DataFrame, "append") else 1)' \
        || die "Legacy inStrain requires pandas <2; install pandas=1.5.3 in the active conda environment."
fi
# inStrain 1.3.9 does not support --version; read the active Python package metadata.
python3 -c 'from importlib.metadata import version; print("inStrain " + version("inStrain"))' >"$LOG_DIR/instrain_version.txt" 2>&1
samtools --version >"$LOG_DIR/samtools_version.txt"
QC_ARGS=("--catalog-fasta" "$CATALOG_FASTA" "--stb" "$STB" "--bam-dir" "$BAM_DIR" "--output-dir" "$OUT_ROOT" "--threads" "$THREADS" "--min-cov" "$MIN_COV" "--min-read-ani" "$MIN_READ_ANI" "--min-freq" "$MIN_FREQ" "--fdr" "$FDR" "--min-breadth" "$MIN_BREADTH" "--min-callable-breadth" "$MIN_CALLABLE_BREADTH" "--min-shared-breadth" "$MIN_SHARED_BREADTH" "--expected-genomes" "$EXPECTED_GENOMES" "--expected-samples" "$EXPECTED_SAMPLES" "--run-compare" "$RUN_COMPARE" "--gene-file" "$GENE_FILE" "--compare-mode" "$INSTRAIN_COMPARE_MODE")
python3 "$HELPER" "${QC_ARGS[@]}" preflight

PROFILE_LIST=()
BAMS=()
SAMPLES=()
# Manifest was validated and sorted by Python; no find/process-substitution failures.
while IFS=$'\t' read -r SAMPLE BAM SAMPLE_OUT; do
    [[ "$SAMPLE" == "sample" && "$BAM" == "bam" ]] && continue
    SAMPLES+=("$SAMPLE")
    BAMS+=("$BAM")
    PROFILE_LIST+=("$SAMPLE_OUT")
done <"$QC_DIR/sample_manifest.tsv"

for I in "${!BAMS[@]}"; do
    SAMPLE="${SAMPLES[$I]}"
    BAM="${BAMS[$I]}"
    SAMPLE_OUT="${PROFILE_LIST[$I]}"
    echo "Profiling $SAMPLE"
    # Validate integrity and reference dictionary even when resuming.
    samtools quickcheck -v "$BAM" || die "BAM quickcheck failed: $BAM"
    python3 "$HELPER" "${QC_ARGS[@]}" bam "$BAM"
    # Accept .bam.bai, .bai, and .csi indexes only if current.
    INDEX_OK=0
    for INDEX in "${BAM}.bai" "${BAM%.bam}.bai" "${BAM}.csi" "${BAM%.bam}.csi"; do
        if [[ -s "$INDEX" && ! "$BAM" -nt "$INDEX" ]]; then
            INDEX_OK=1
        fi
    done
    if [[ "$INDEX_OK" == 0 ]]; then
        samtools index -@ "$THREADS" "$BAM"
    fi
    samtools idxstats "$BAM" >/dev/null
    SIGNATURE="$(python3 "$HELPER" "${QC_ARGS[@]}" signature "$BAM")"
    MARKER="$SAMPLE_OUT/.pipeline_complete.sha256"
    if [[ -f "$MARKER" ]]; then
        [[ "$(cat "$MARKER")" == "$SIGNATURE" ]] || die "Inputs/settings changed for $SAMPLE; use a new OUT_ROOT."
        python3 "$HELPER" "${QC_ARGS[@]}" table "$SAMPLE_OUT" genome_info.tsv >/dev/null
        echo "Resuming: completed profile $SAMPLE"
    else
        [[ ! -e "$SAMPLE_OUT" ]] || die "Untracked/incomplete profile exists: $SAMPLE_OUT. Move it aside or use a new OUT_ROOT."
        CMD=(inStrain profile "$BAM" "$CATALOG_FASTA" -o "$SAMPLE_OUT" -s "$STB" -p "$THREADS"
             --min_cov "$MIN_COV" --min_read_ani "$MIN_READ_ANI" --min_freq "$MIN_FREQ" --fdr "$FDR")
        [[ -z "$GENE_FILE" ]] || CMD+=(-g "$GENE_FILE")
        printf '%q ' "${CMD[@]}" >"$LOG_DIR/$SAMPLE.profile.command.txt"
        printf '\n' >>"$LOG_DIR/$SAMPLE.profile.command.txt"
        "${CMD[@]}" 2>&1 | tee "$LOG_DIR/$SAMPLE.profile.log"
        python3 "$HELPER" "${QC_ARGS[@]}" table "$SAMPLE_OUT" genome_info.tsv >/dev/null
        printf '%s\n' "$SIGNATURE" >"$MARKER"
    fi
done

python3 "$HELPER" "${QC_ARGS[@]}" summarize
mapfile -t COMPARE_PROFILES <"$QC_DIR/comparison_profiles.txt"
if [[ "$RUN_COMPARE" == 1 && ${#COMPARE_PROFILES[@]} -ge 2 ]]; then
    COMPARE_OUT="$COMPARE_DIR/all_samples.IS.COMPARE"
    SIGNATURE="$(python3 "$HELPER" "${QC_ARGS[@]}" compare_signature)"
    MARKER="$COMPARE_OUT/.pipeline_complete.sha256"
    if [[ -f "$MARKER" ]]; then
        [[ "$(cat "$MARKER")" == "$SIGNATURE" ]] || die "Comparison inputs/settings changed; use a new OUT_ROOT."
        python3 "$HELPER" "${QC_ARGS[@]}" table "$COMPARE_OUT" genomeWide_compare.tsv >/dev/null
        echo "Resuming: completed comparison"
    else
        [[ ! -e "$COMPARE_OUT" ]] || die "Untracked/incomplete comparison: $COMPARE_OUT. Move aside or use a new OUT_ROOT."
        CMD=(inStrain compare -i "${COMPARE_PROFILES[@]}" -p "$THREADS" -o "$COMPARE_OUT"
             --min_cov "$MIN_COV" --min_freq "$MIN_FREQ" --fdr "$FDR")
        if [[ "$INSTRAIN_COMPARE_MODE" == database ]]; then
            CMD+=(-s "$STB" --database_mode --breadth "$MIN_CALLABLE_BREADTH" -cov "$MIN_SHARED_BREADTH")
        else
            echo "Using legacy compare; genome-wide aggregation and coverage QC follow."
        fi
        printf '%q ' "${CMD[@]}" >"$LOG_DIR/all_samples.compare.command.txt"
        printf '\n' >>"$LOG_DIR/all_samples.compare.command.txt"
        "${CMD[@]}" 2>&1 | tee "$LOG_DIR/all_samples.compare.log"
        if [[ "$INSTRAIN_COMPARE_MODE" == legacy ]]; then
            CMD=(inStrain genome_wide -i "$COMPARE_OUT" -s "$STB" -p "$THREADS")
            printf '%q ' "${CMD[@]}" >"$LOG_DIR/all_samples.genome_wide.command.txt"
            printf '\n' >>"$LOG_DIR/all_samples.genome_wide.command.txt"
            "${CMD[@]}" 2>&1 | tee "$LOG_DIR/all_samples.genome_wide.log"
        fi
        python3 "$HELPER" "${QC_ARGS[@]}" table "$COMPARE_OUT" genomeWide_compare.tsv >/dev/null
        printf '%s\n' "$SIGNATURE" >"$MARKER"
    fi
    python3 "$HELPER" "${QC_ARGS[@]}" filter_compare "$COMPARE_OUT"
else
    echo "Comparison skipped: disabled, or no species qualifies in two samples."
fi
echo "Complete. Raw profiles: $PROFILE_DIR"
echo "Coverage QC and filtered results: $QC_DIR"
# No depth models or gene annotation joins are performed by this script.
