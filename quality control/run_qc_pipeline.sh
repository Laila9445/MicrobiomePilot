#!/usr/bin/env bash
# ==============================================================================
# MicrobiomePilot — Stage 0 & Stage 1 Quality Control Pipeline (Bash)
# Cohort   : Full 70 IBD & Control Patients (70 paired-end samples = 140 FASTQ files) + Mock-12
# Amplicon : 16S rRNA V4 (515F/806R), Illumina MiniSeq 2x250 bp (PRJNA398089)
# Workflow :
#   1. Pre-flight Stage 0/1 input & study-design validation across all 70 patients (C01-C09)
#   2. Pre-trimming FastQC (v0.12.1) + MultiQC (v1.35) -> multiqc_before_trimming.html (140 files)
#   3. Paired-end amplicon trimming & expected-error filtering (70 patients + Mock-12):
#      truncLen = (230, 180), truncQ = 2, maxN = 0, maxEE = (2.0, 2.0)
#   4. Post-trimming FastQC (v0.12.1) + MultiQC (v1.35) -> multiqc_after_trimming.html (140 files)
#   5. Generate all 25 side-by-side Before/After & IBDMDB Portal comparison figures
# ==============================================================================

set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
QC_DIR="${PROJECT_ROOT}/quality control"
MANIFEST="${PROJECT_ROOT}/data/ibd/fastq_manifest.csv"
METADATA="${PROJECT_ROOT}/data/ibd/metadata/sample_metadata.csv"

WORK_TMP="${PROJECT_ROOT}/_qc_work_tmp"
FQC_BEFORE="${WORK_TMP}/fqc_raw70"
FQC_AFTER="${WORK_TMP}/fqc_trim70"
TRIM_DIR="${QC_DIR}/trimmed_fastq"

THREADS="${THREADS:-8}"
TRUNC_F="${TRUNC_F:-230}"
TRUNC_R="${TRUNC_R:-180}"
MAX_EE_F="${MAX_EE_F:-2.0}"
MAX_EE_R="${MAX_EE_R:-2.0}"

mkdir -p "${FQC_BEFORE}" "${FQC_AFTER}" "${TRIM_DIR}"

run_fastqc() {
    local outdir="$1"
    shift
    if command -v fastqc >/dev/null 2>&1; then
        fastqc --outdir "${outdir}" --threads "${THREADS}" --nogroup --quiet "$@"
    else
        local java_bin="${PROJECT_ROOT}/tools/jre21/bin/java.exe"
        local fqc_home="${PROJECT_ROOT}/tools/FastQC"
        local sep=";"
        [[ "$(uname -s)" == "Linux" || "$(uname -s)" == "Darwin" ]] && sep=":"
        "${java_bin}" -Xmx3072m \
            "-Dfastqc.output_dir=${outdir}" \
            "-Dfastqc.threads=${THREADS}" \
            "-Dfastqc.nogroup=true" \
            "-Dfastqc.quiet=true" \
            -cp "${fqc_home}${sep}${fqc_home}/sam-1.103.jar${sep}${fqc_home}/jbzip2-0.9.jar${sep}${fqc_home}/cisd-jhdf5.jar" \
            uk.ac.babraham.FastQC.FastQCApplication "$@"
    fi
}

echo "======================================================================"
echo "[1/5] Stage 0 & Stage 1 Pre-Flight Validation (All 70 Patients = 140 Files)"
echo "======================================================================"
[[ -f "${MANIFEST}" ]] || { echo "ERROR: Manifest missing: ${MANIFEST}" >&2; exit 1; }
[[ -f "${METADATA}" ]] || { echo "ERROR: Metadata missing: ${METADATA}" >&2; exit 1; }
python "${PROJECT_ROOT}/scripts/qc_stage1_validate.py"

RAW_FASTQS=()
while IFS=, read -r sample_id r1_name r2_name r1_rel r2_rel _rest; do
    [[ "${sample_id}" == "sample_id" || -z "${sample_id}" ]] && continue
    r1_abs="${PROJECT_ROOT}/${r1_rel}"
    r2_abs="${PROJECT_ROOT}/${r2_rel}"
    [[ -s "${r1_abs}" ]] || { echo "ERROR: Missing R1 for ${sample_id}: ${r1_abs}" >&2; exit 1; }
    [[ -s "${r2_abs}" ]] || { echo "ERROR: Missing R2 for ${sample_id}: ${r2_abs}" >&2; exit 1; }
    RAW_FASTQS+=("${r1_abs}" "${r2_abs}")
done < <(tr -d '\r' < "${MANIFEST}")

echo "Verified ${#RAW_FASTQS[@]} raw paired-end FASTQ files (expected 140)."
[[ "${#RAW_FASTQS[@]}" -eq 140 ]] || { echo "ERROR: Expected 140 raw FASTQ files, got ${#RAW_FASTQS[@]}" >&2; exit 1; }

echo "======================================================================"
echo "[2/5] Pre-Trimming FastQC + MultiQC (140 Raw Paired-End Files)"
echo "======================================================================"
run_fastqc "${FQC_BEFORE}" "${RAW_FASTQS[@]}"

python -m multiqc "${FQC_BEFORE}" \
    --outdir "${WORK_TMP}" \
    --filename "multiqc_before_trimming.html" \
    --title "MicrobiomePilot — All 70 Patients Paired-End 16S V4 BEFORE Trimming (140 Raw Files)" \
    --force
cp "${WORK_TMP}/multiqc_before_trimming.html" "${QC_DIR}/multiqc_before_trimming.html"
[[ -s "${QC_DIR}/multiqc_before_trimming.html" ]] || { echo "ERROR: multiqc_before_trimming.html missing!" >&2; exit 1; }

echo "======================================================================"
echo "[3/5] Paired-End Trimming & Filtering (70 Patients + Mock-12, truncLen=${TRUNC_F}/${TRUNC_R})"
echo "======================================================================"
python "${PROJECT_ROOT}/scripts/qc_trim_all70_and_mock.py" \
    --trunc-f "${TRUNC_F}" \
    --trunc-r "${TRUNC_R}" \
    --max-ee-f "${MAX_EE_F}" \
    --max-ee-r "${MAX_EE_R}"

TRIMMED_PATIENT_FASTQS=()
while IFS=, read -r sample_id r1_name r2_name _rest; do
    [[ "${sample_id}" == "sample_id" || -z "${sample_id}" ]] && continue
    t1="${TRIM_DIR}/${sample_id}/${r1_name}"
    t2="${TRIM_DIR}/${sample_id}/${r2_name}"
    [[ -s "${t1}" && -s "${t2}" ]] || { echo "ERROR: Missing trimmed pair for ${sample_id}" >&2; exit 1; }
    TRIMMED_PATIENT_FASTQS+=("${t1}" "${t2}")
done < <(tr -d '\r' < "${MANIFEST}")

echo "Verified ${#TRIMMED_PATIENT_FASTQS[@]} trimmed patient FASTQ files (expected 140)."
[[ "${#TRIMMED_PATIENT_FASTQS[@]}" -eq 140 ]] || { echo "ERROR: Expected 140 trimmed files!" >&2; exit 1; }

echo "======================================================================"
echo "[4/5] Post-Trimming FastQC + MultiQC (140 Trimmed Paired-End Files)"
echo "======================================================================"
run_fastqc "${FQC_AFTER}" "${TRIMMED_PATIENT_FASTQS[@]}"

python -m multiqc "${FQC_AFTER}" \
    --outdir "${WORK_TMP}" \
    --filename "multiqc_after_trimming.html" \
    --title "MicrobiomePilot — All 70 Patients Paired-End 16S V4 AFTER Trimming (140 Files, truncLen ${TRUNC_F}/${TRUNC_R})" \
    --force
cp "${WORK_TMP}/multiqc_after_trimming.html" "${QC_DIR}/multiqc_after_trimming.html"
[[ -s "${QC_DIR}/multiqc_after_trimming.html" ]] || { echo "ERROR: multiqc_after_trimming.html missing!" >&2; exit 1; }

echo "======================================================================"
echo "[5/5] Generating All 25 Side-by-Side Figures & Cleaning Temporary Scratch"
echo "======================================================================"
python "${PROJECT_ROOT}/scripts/generate_qc_figures.py"
rm -rf "${WORK_TMP}"

echo "======================================================================"
echo "Quality Control Pipeline Completed Successfully (70 Patients = 140 Files)"
echo "  Before-trimming MultiQC : ${QC_DIR}/multiqc_before_trimming.html"
echo "  After-trimming MultiQC  : ${QC_DIR}/multiqc_after_trimming.html"
echo "  Illustrated QC Report   : ${QC_DIR}/quality_control_report.html"
echo "======================================================================"
