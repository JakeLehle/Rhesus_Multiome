#!/usr/bin/env bash
#SBATCH --job-name=arc09_preflight
#SBATCH --partition=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --output=/master/jlehle/WORKING/LOGS/arc09_preflight_%j.out
# =============================================================================
# ARC_09_preflight.sh  [Brain|Colon|both]  [--shell-only]
#
# Read-only preflight for the DA recompute and the motif analysis. Answers the
# questions in section 6 of
#   claude/Rhesus_Multiome_DA_recompute_and_motif_plan_2026-11-12.md
# so the next scripts (ARC_10 onward) are written against measured facts.
#
#   6A  what is on the server      files, environments, binaries, cell counts
#   6B  what the vendor did        nothing was supplied by Genohub, so every
#                                  answer here is INFERRED from their own tables
#                                  and from our rebuilt object, and is labelled
#                                  as inferred wherever it is printed
#
# Two halves:
#
#   this file              the shell half. Seconds. Reference files, JASPAR,
#                          the meme_suite binaries, the vendor's notes, the
#                          count outputs, cluster resources.
#   ARC_09_preflight.R     the R half. Loads the object, so it wants the queue.
#                          Cells per animal, Gate C projection, the vendor's
#                          FindMarkers settings back-calculated, which group
#                          was ident.1, the label audit, and how many JASPAR
#                          TFs resolve in the RNA assay.
#
# USAGE
#
#   # the shell half only, interactively, a few seconds:
#   bash /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_09_preflight.sh Brain --shell-only
#
#   # both halves on the queue (brain first, per the plan):
#   sbatch --job-name=arc09_brain \
#          --output=/master/jlehle/WORKING/LOGS/arc09_preflight_Brain_%j.out \
#          /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_09_preflight.sh Brain
#
#   sbatch --job-name=arc09_colon \
#          --output=/master/jlehle/WORKING/LOGS/arc09_preflight_Colon_%j.out \
#          /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_09_preflight.sh Colon
#
# SLURM copies this script to /var/spool/slurmd/job<id>/, so nothing here is
# resolved relative to the script's own location. SCRIPT_DIR is absolute.
#
# WRITES only into ${OUT_DIR}. Changes nothing else.
#
# Jake Lehle, 2026-11
# =============================================================================

set -uo pipefail

# -----------------------------------------------------------------------------
# Cell 1: parameters
# -----------------------------------------------------------------------------

SCRIPT_DIR="/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome"
ROOT="/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome"
ANALYSIS_ROOT="/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome_ANALYSIS"
TIDY_DIR="${ANALYSIS_ROOT}/01_tidy"
COUNT_ROOT="${ANALYSIS_ROOT}/02_arc/02_count"
OBJ_ROOT="${ANALYSIS_ROOT}/02_arc/04_objects"
OUT_DIR="${ANALYSIS_ROOT}/02_arc/09_preflight"

REF_DIR="/master/jlehle/WORKING/REFS/Mmul8"
GENOME_FA="${REF_DIR}/genome.fa"
JASPAR_MEME="${REF_DIR}/jaspar_core_vertebrates.meme"
JASPAR_PFM="${REF_DIR}/jaspar_core_vertebrates.pfm"
XWALK_TSV="${REF_DIR}/ensmmug_to_symbol.tsv"

CONDA_BASE="/master/jlehle/anaconda3"
R_ENV="multiome_R"
MOTIF_ENV="meme_suite"
MEME_BIN="${CONDA_BASE}/envs/${MOTIF_ENV}/bin"

R_SCRIPT="${SCRIPT_DIR}/ARC_09_preflight.R"

EXPECT_CONTIGS=23          # chr1..chr20, chrX, chrY, chrM
EXPECT_LIBRARIES=20

# -----------------------------------------------------------------------------
# Cell 2: arguments and plumbing
# -----------------------------------------------------------------------------

TISSUE_ARG="Brain"
SHELL_ONLY=0
for a in "$@"; do
  case "${a}" in
    Brain|Colon|both) TISSUE_ARG="${a}" ;;
    --shell-only)     SHELL_ONLY=1 ;;
    *) echo "usage: ARC_09_preflight.sh [Brain|Colon|both] [--shell-only]"; exit 2 ;;
  esac
done

mkdir -p "${OUT_DIR}" 2>/dev/null || { echo "FATAL: cannot create ${OUT_DIR}"; exit 1; }
SHELL_LOG="${OUT_DIR}/preflight_shell.log"
: > "${SHELL_LOG}"

say()   { echo "$*" | tee -a "${SHELL_LOG}"; }
hdr()   { say ""; say "============================================================================"; say "$*"; say "============================================================================"; }
subh()  { say ""; say "--- $* ---"; }
ok()    { say "  [ok]    $*"; }
warnx() { say "  [warn]  $*"; }
miss()  { say "  [MISSING] $*"; }

N_MISSING=0
need_file() {
  # need_file <path> <what it is>
  if [[ -s "$1" ]]; then
    ok "$(printf '%-34s %8s  %s' "$2" "$(du -h "$1" | cut -f1)" "$1")"
    return 0
  elif [[ -e "$1" ]]; then
    miss "$2 exists but is EMPTY: $1"
  else
    miss "$2 not found: $1"
  fi
  N_MISSING=$((N_MISSING + 1))
  return 1
}

hdr "ARC_09_preflight (shell half)  $(date '+%Y-%m-%d %H:%M:%S')"
say "host:    $(hostname)"
say "tissue:  ${TISSUE_ARG}"
say "out:     ${OUT_DIR}"
say "mode:    $([[ ${SHELL_ONLY} -eq 1 ]] && echo 'shell half only' || echo 'shell half, then the R half')"

# -----------------------------------------------------------------------------
# Cell 3: the reference
# -----------------------------------------------------------------------------

hdr "6A.1  Reference genome"

if need_file "${GENOME_FA}" "genome.fa"; then
  if need_file "${GENOME_FA}.fai" "genome.fa.fai"; then
    n_contig="$(wc -l < "${GENOME_FA}.fai")"
    say "  contigs in the index: ${n_contig}"
    awk '{printf "    %-8s %12d\n", $1, $2}' "${GENOME_FA}.fai" | tee -a "${SHELL_LOG}"
    if [[ "${n_contig}" -eq "${EXPECT_CONTIGS}" ]]; then
      ok "${EXPECT_CONTIGS} contigs, as expected"
    else
      warnx "expected ${EXPECT_CONTIGS} contigs, found ${n_contig}"
    fi
    if grep -q '^chr' "${GENOME_FA}.fai"; then ok "contig names carry the chr prefix, matching the peak ids"
    else warnx "contig names do NOT start with chr; bedtools getfasta on chr-named peaks will return nothing"; fi
  fi

  # Soft-masking. MEME tools treat lowercase as sequence like any other, but
  # whether repeats are lowercase decides whether we CAN mask them later, and it
  # should be known before the first motif run rather than after.
  subh "soft-masking, sampled from the first 200,000 sequence lines"
  sample="$(awk 'NR>200001{exit} !/^>/' "${GENOME_FA}" | tr -d '\n')"
  n_tot="${#sample}"
  n_low="$(printf '%s' "${sample}" | tr -cd 'acgt' | wc -c)"
  n_n="$(printf '%s' "${sample}" | tr -cd 'Nn' | wc -c)"
  unset sample
  if [[ "${n_tot}" -gt 0 ]]; then
    say "  bases sampled: ${n_tot}   lowercase acgt: ${n_low}   N: ${n_n}"
    awk -v l="${n_low}" -v t="${n_tot}" 'BEGIN{printf "  lowercase fraction: %.3f\n", l/t}' | tee -a "${SHELL_LOG}"
    if [[ "${n_low}" -gt 0 ]]; then ok "genome.fa is SOFT-MASKED (repeats in lowercase)"
    else ok "genome.fa is UNMASKED (no lowercase bases in the sample)"; fi
  else
    warnx "could not sample any sequence from ${GENOME_FA}"
  fi
fi

need_file "${REF_DIR}/genes.gtf" "genes.gtf" || true

# -----------------------------------------------------------------------------
# Cell 4: JASPAR
# -----------------------------------------------------------------------------

hdr "6A.2  JASPAR motif database"

if need_file "${JASPAR_MEME}" "JASPAR, MEME format"; then
  n_motif="$(grep -c '^MOTIF' "${JASPAR_MEME}")"
  say "  motifs: ${n_motif}"
  say "  header:"
  head -n 12 "${JASPAR_MEME}" | sed 's/^/    /' | tee -a "${SHELL_LOG}"
  say "  first three MOTIF lines (the R half parses TF names out of these):"
  grep -m 3 '^MOTIF' "${JASPAR_MEME}" | sed 's/^/    /' | tee -a "${SHELL_LOG}"
  if [[ "${n_motif}" -lt 500 ]]; then
    warnx "fewer than 500 motifs; the 2024 CORE vertebrates non-redundant set should be several hundred more"
  else
    ok "motif count is in the expected range for JASPAR CORE vertebrates"
  fi
  if grep -q -i -E '<html|<!DOCTYPE' "${JASPAR_MEME}"; then
    warnx "the file contains HTML, so the download saved an error page"
  fi
fi
if [[ -s "${JASPAR_PFM}" ]]; then ok "JASPAR-format copy also present: ${JASPAR_PFM}"
else say "  (no JASPAR-format .pfm copy; only the MEME-format file is needed)"; fi

subh "Ensembl ID to symbol crosswalk from ARC_08"
if [[ -s "${XWALK_TSV}" ]]; then
  ok "$(wc -l < "${XWALK_TSV}") rows  ${XWALK_TSV}"
else
  warnx "no crosswalk at ${XWALK_TSV}"
  say  "          The R half will still run. It matters later: a third of Mmul8"
  say  "          genes carry no symbol, so a TF named only by its ENSMMUG id"
  say  "          cannot be matched to a JASPAR motif name without it."
fi

# -----------------------------------------------------------------------------
# Cell 5: the MEME suite and bedtools
# -----------------------------------------------------------------------------

hdr "6A.3  Motif tools in the ${MOTIF_ENV} environment"

if [[ -d "${MEME_BIN}" ]]; then
  ok "environment found: ${CONDA_BASE}/envs/${MOTIF_ENV}"
  for b in xstreme sea streme meme tomtom fimo ame centrimo bedtools; do
    if [[ -x "${MEME_BIN}/${b}" ]]; then
      v="$(PATH="${MEME_BIN}:${PATH}" "${MEME_BIN}/${b}" --version 2>&1 | head -1)"
      ok "$(printf '%-10s %s' "${b}" "${v}")"
    else
      miss "$(printf '%-10s not in %s' "${b}" "${MEME_BIN}")"
      N_MISSING=$((N_MISSING + 1))
    fi
  done

  # The threshold-free fallback in the plan uses AME's ranked mode. Print the
  # options this installed version actually offers rather than trusting recall.
  if [[ -x "${MEME_BIN}/ame" ]]; then
    subh "AME scoring and method options in this version"
    PATH="${MEME_BIN}:${PATH}" "${MEME_BIN}/ame" --help 2>&1 \
      | grep -i -E -- '--scoring|--method|--control|--hit-lo-fraction' \
      | sed 's/^/    /' | tee -a "${SHELL_LOG}"
  fi
  if [[ -x "${MEME_BIN}/sea" ]]; then
    subh "SEA control and output options in this version"
    PATH="${MEME_BIN}:${PATH}" "${MEME_BIN}/sea" --help 2>&1 \
      | grep -i -E -- '--n |--order|--thresh|--qvalue|--text|--bfile' \
      | sed 's/^/    /' | tee -a "${SHELL_LOG}"
  fi
else
  miss "environment ${MOTIF_ENV} not found at ${CONDA_BASE}/envs/${MOTIF_ENV}"
  N_MISSING=$((N_MISSING + 1))
  say "  conda environments present:"
  ls -1 "${CONDA_BASE}/envs" 2>/dev/null | sed 's/^/    /' | tee -a "${SHELL_LOG}"
fi

# -----------------------------------------------------------------------------
# Cell 6: the inputs the recompute reads
# -----------------------------------------------------------------------------

hdr "6A.4  Objects, tidy tables and fragment files"

subh "rebuilt objects"
for t in Brain Colon; do
  need_file "${OBJ_ROOT}/${t}/seurat_${t}_rebuilt.rds" "object, ${t}" || true
  if [[ -s "${OBJ_ROOT}/${t}/annotation_${t}_crosswalked.rds" ]]; then
    ok "crosswalked annotation present for ${t}"
  else
    say "    (no crosswalked annotation for ${t}; ARC_08 has not been applied)"
  fi
done

subh "tidy tables"
for f in peaks_da.csv genes_rna.csv peak_gene_map.csv peak_universe_estimate.csv floor_summary.csv warnings.csv; do
  if need_file "${TIDY_DIR}/${f}" "${f}"; then
    say "$(printf '            %s rows' "$(($(wc -l < "${TIDY_DIR}/${f}") - 1))")"
  fi
done
if [[ -s "${TIDY_DIR}/peak_universe_estimate.csv" ]]; then
  subh "vendor's tested peak universe (Bonferroni back-calculation, from MULTIOME_01)"
  awk -F, 'NR==1{next} $5=="" {next}
           {v=$5+0; n[$1]++; if(!($1 in lo)||v<lo[$1])lo[$1]=v; if(!($1 in hi)||v>hi[$1])hi[$1]=v}
           END{for(t in n) printf "    %-6s %d groups, n_tests_est %.0f to %.0f\n", t, n[t], lo[t], hi[t]}' \
      "${TIDY_DIR}/peak_universe_estimate.csv" | tee -a "${SHELL_LOG}"
fi

subh "fragment files"
n_frag=0; n_tbi=0
while IFS= read -r -d '' fp; do
  n_frag=$((n_frag + 1))
  if [[ -s "${fp}.tbi" ]]; then n_tbi=$((n_tbi + 1)); else warnx "no .tbi beside ${fp}"; fi
done < <(find "${COUNT_ROOT}" -maxdepth 3 -name 'atac_fragments.tsv.gz' -print0 2>/dev/null)
say "  fragment files: ${n_frag}   with index: ${n_tbi}"
if [[ "${n_frag}" -eq "${EXPECT_LIBRARIES}" && "${n_tbi}" -eq "${EXPECT_LIBRARIES}" ]]; then
  ok "all ${EXPECT_LIBRARIES} libraries have fragments and an index"
else
  warnx "expected ${EXPECT_LIBRARIES} of each"
fi

# -----------------------------------------------------------------------------
# Cell 7: anything the vendor wrote down
#
# Section 6B has no answers from Genohub. Before inferring their settings from
# the numbers, print every note, readme, methods file and script that shipped
# in the delivery, because one sentence in a note outranks any back-calculation.
# -----------------------------------------------------------------------------

hdr "6B.1  Notes, methods and scripts in the vendor delivery"

mapfile -d '' NOTE_FILES < <(find "${ROOT}" -mindepth 2 -maxdepth 6 -type f \
    \( -iname '*note*' -o -iname '*readme*' -o -iname '*method*' \
       -o -iname '*.Rmd' -o -iname '*.R' -o -iname '*.ipynb' -o -iname '*param*' \) \
    -not -path '*/.git/*' -not -path '*/Raw Data_Colon_Brain/*' -print0 2>/dev/null)

if [[ "${#NOTE_FILES[@]}" -eq 0 ]]; then
  warnx "no note, readme, methods or script file found under ${ROOT}"
else
  say "  ${#NOTE_FILES[@]} candidate file(s):"
  for f in "${NOTE_FILES[@]}"; do say "    ${f}"; done
  for f in "${NOTE_FILES[@]}"; do
    case "${f,,}" in
      *.txt|*.md|*.r|*.rmd)
        subh "${f}"
        head -n 120 "${f}" | cut -c1-240 | sed 's/^/    | /' | tee -a "${SHELL_LOG}"
        n_l="$(wc -l < "${f}")"
        [[ "${n_l}" -gt 120 ]] && say "    ... (${n_l} lines in all, first 120 shown)"
        ;;
      *) say "    (not printed, not plain text: ${f})" ;;
    esac
  done
  subh "any mention of the FindMarkers settings in those files"
  grep -H -n -i -E 'FindMarkers|test\.use|min\.pct|logfc|latent|ident\.1|ident\.2|TFIDF|RunTFIDF|only\.pos|aggr|MACS|CallPeaks' \
       "${NOTE_FILES[@]}" 2>/dev/null | cut -c1-260 | sed 's/^/    /' | tee -a "${SHELL_LOG}" \
    || true
fi

subh "spreadsheets and documents in the delivery (not parsed here, listed so they can be opened)"
find "${ROOT}" -mindepth 1 -maxdepth 5 -type f \
     \( -iname '*.xlsx' -o -iname '*.docx' -o -iname '*.pptx' -o -iname '*.pdf' -o -iname '*.html' \) \
     -not -path '*/.git/*' 2>/dev/null | sed 's/^/    /' | head -n 60 | tee -a "${SHELL_LOG}"

# -----------------------------------------------------------------------------
# Cell 8: resources
# -----------------------------------------------------------------------------

hdr "6A.5  Resources for the recompute"

say "  this node: $(nproc) cores, $(free -g 2>/dev/null | awk '/^Mem:/{print $2}') GB RAM"
if command -v sinfo >/dev/null 2>&1; then
  subh "partition 'normal'"
  sinfo -p normal -o '%P %a %l %D %c %m %t' 2>/dev/null | sed 's/^/    /' | tee -a "${SHELL_LOG}"
else
  say "  (sinfo not on PATH here)"
fi
subh "disk under ${ANALYSIS_ROOT}"
df -h "${ANALYSIS_ROOT}" 2>/dev/null | sed 's/^/    /' | tee -a "${SHELL_LOG}"

# -----------------------------------------------------------------------------
# Cell 9: shell summary
# -----------------------------------------------------------------------------

hdr "Shell half done"
if [[ "${N_MISSING}" -eq 0 ]]; then
  ok "nothing missing"
else
  warnx "${N_MISSING} item(s) missing; search this log for [MISSING]"
fi
say "  log: ${SHELL_LOG}"

if [[ "${SHELL_ONLY}" -eq 1 ]]; then
  say ""
  say "  --shell-only was given, so the R half was not run. Submit it with:"
  say "    sbatch --job-name=arc09_${TISSUE_ARG,,} \\"
  say "           --output=/master/jlehle/WORKING/LOGS/arc09_preflight_${TISSUE_ARG}_%j.out \\"
  say "           ${SCRIPT_DIR}/ARC_09_preflight.sh ${TISSUE_ARG}"
  exit 0
fi

# -----------------------------------------------------------------------------
# Cell 10: the R half
# -----------------------------------------------------------------------------

hdr "R half"

if [[ ! -s "${R_SCRIPT}" ]]; then
  miss "R script not found: ${R_SCRIPT}"
  exit 1
fi

# shellcheck disable=SC1091
source "${CONDA_BASE}/bin/activate" "${R_ENV}" || { echo "FATAL: could not activate ${R_ENV}"; exit 1; }
export PATH="${CONDA_PREFIX}/bin:${PATH}"
say "  conda env: ${CONDA_DEFAULT_ENV:-unknown}   Rscript: $(command -v Rscript)"

if [[ "${TISSUE_ARG}" == "both" ]]; then TISSUES=(Brain Colon); else TISSUES=("${TISSUE_ARG}"); fi

RC=0
for t in "${TISSUES[@]}"; do
  say ""
  say "  running: Rscript ${R_SCRIPT} ${t}"
  Rscript "${R_SCRIPT}" "${t}" 2>&1 | tee "${OUT_DIR}/preflight_R_${t}.log"
  rc="${PIPESTATUS[0]}"
  if [[ "${rc}" -ne 0 ]]; then warnx "R half exited ${rc} for ${t}"; RC="${rc}"; fi
done

hdr "ARC_09_preflight done  $(date '+%Y-%m-%d %H:%M:%S')"
say "  everything is in ${OUT_DIR}"
say "  the two files to send back: preflight_shell.log and preflight_answers_<tissue>.csv"
exit "${RC}"
