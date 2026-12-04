#!/usr/bin/env bash
#SBATCH --job-name=arc10_da
#SBATCH --partition=normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=48:00:00
#SBATCH --output=/master/jlehle/WORKING/LOGS/arc10_da_%j.out
# =============================================================================
# ARC_10_submit.sh  <Brain|Colon>  [flags passed through to the R script]
#
# Submits ARC_10_recompute_da.R. Every argument after the tissue goes straight
# to the R script, so the same flags work here.
#
#   # quick check first: one cell type, no Tier 1, a few minutes
#   sbatch --job-name=arc10_brain_test \
#          --output=/master/jlehle/WORKING/LOGS/arc10_da_Brain_test_%j.out \
#          /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_10_submit.sh Brain --only=Microglia_1 --no-tier1
#
#   # the full brain recompute
#   sbatch --job-name=arc10_brain \
#          --output=/master/jlehle/WORKING/LOGS/arc10_da_Brain_%j.out \
#          /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_10_submit.sh Brain
#
#   # pseudobulk only, if Layer A misbehaves
#   sbatch --job-name=arc10_brain_B \
#          --output=/master/jlehle/WORKING/LOGS/arc10_da_Brain_B_%j.out \
#          /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_10_submit.sh Brain --layers=B
#
# SLURM copies this file to /var/spool/slurmd/job<id>/, so the R script is named
# by an absolute path and nothing is resolved relative to this file.
#
# Layer A results are checkpointed per cell type under
#   02_arc/10_da/<tissue>/layerA_checkpoints/
# so a job that dies resumes from the next cell type. Resubmitting is safe.
#
# Jake Lehle, 2026-11
# =============================================================================

set -uo pipefail

SCRIPT_DIR="/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome"
R_SCRIPT="${SCRIPT_DIR}/ARC_10_recompute_da.R"
CONDA_BASE="/master/jlehle/anaconda3"
R_ENV="${ARC_CONDA_ENV:-multiome_R}"

if [[ $# -lt 1 ]]; then
  echo "usage: ARC_10_submit.sh <Brain|Colon> [--layers=AB|A|B] [--only=TOKEN,...] [--no-tier1]"
  exit 2
fi
case "$1" in
  Brain|Colon) ;;
  *) echo "tissue must be Brain or Colon, got '$1'"; exit 2 ;;
esac

if [[ ! -s "${R_SCRIPT}" ]]; then
  echo "FATAL: R script not found or empty: ${R_SCRIPT}"
  exit 1
fi
# The mix-up that cost a run on ARC_09: a shell script saved under the .R name.
if ! head -n 1 "${R_SCRIPT}" | grep -q 'Rscript'; then
  echo "FATAL: ${R_SCRIPT} does not start with an Rscript shebang."
  echo "       first line is: $(head -n 1 "${R_SCRIPT}")"
  echo "       The wrong file was probably saved under this name."
  exit 1
fi

echo "============================================================================"
echo "ARC_10_submit  $(date '+%Y-%m-%d %H:%M:%S')   host $(hostname)"
echo "============================================================================"
echo "  args:   $*"
echo "  script: ${R_SCRIPT}"
echo "  job:    ${SLURM_JOB_ID:-not under SLURM}   cpus ${SLURM_CPUS_PER_TASK:-n/a}"

# shellcheck disable=SC1091
source "${CONDA_BASE}/bin/activate" "${R_ENV}" || { echo "FATAL: could not activate ${R_ENV}"; exit 1; }
export PATH="${CONDA_PREFIX}/bin:${PATH}"
echo "  env:    ${CONDA_DEFAULT_ENV:-unknown}   Rscript $(command -v Rscript)"
echo ""

Rscript "${R_SCRIPT}" "$@"
rc=$?
echo ""
echo "ARC_10_submit finished with exit code ${rc}  $(date '+%Y-%m-%d %H:%M:%S')"
exit "${rc}"
