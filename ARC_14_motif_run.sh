#!/usr/bin/env bash
#SBATCH --job-name=arc14_motif
#SBATCH --partition=normal
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=/master/jlehle/WORKING/LOGS/arc14_motif_%j.out
# =============================================================================
# ARC_14_motif_run.sh  <Brain|Colon>  [--force] [--skip-sea] [--skip-xstreme]
#                                     [--skip-fimo] [--no-trimmed]
#
# Runs the MEME Suite on the sets ARC_13 wrote. No statistics of its own and no
# interpretation: it runs the tools, collects their tables, and prints counts.
# ARC_15 reads the tables.
#
#   sbatch --job-name=arc14_brain \
#          --output=/master/jlehle/WORKING/LOGS/arc14_motif_Brain_%j.out \
#          /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_14_motif_run.sh Brain
#
#   # enrichment only, a few minutes, to look before the slow de novo step:
#   sbatch --job-name=arc14_brain_sea \
#          --output=/master/jlehle/WORKING/LOGS/arc14_motif_Brain_sea_%j.out \
#          /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_14_motif_run.sh Brain --skip-xstreme
#
# READS   02_arc/13_motif_regions/<tissue>/motif_run_list_<tissue>.tsv
#         the FASTA files that list names
#         02_arc/13_motif_regions/<tissue>/named_peaks_<tissue>.fa
#         /master/jlehle/WORKING/REFS/Mmul8/jaspar_core_vertebrates.meme
# WRITES  only into 02_arc/14_motif_run/<tissue>/
#
# -----------------------------------------------------------------------------
# WHAT RUNS
# -----------------------------------------------------------------------------
#
# STEP 1  SEA, known motifs, every runnable set, twice:
#           fg    foreground against its matched background      the result
#           ctrl  negative control against the SAME background   the false-positive check
#         The control is a matched draw of non-significant peaks, tested as if
#         it were a foreground. Nothing should come up in it. What does is the
#         method's false-positive floor for that set.
#         Every motif is written, not only the significant ones, so ARC_15 can
#         adjust across sets and compare fg with ctrl motif by motif.
#
# STEP 2  XSTREME, de novo discovery (STREME and MEME), on the sets named in
#         XSTREME_SETS, fg and ctrl. After each, the de novo motifs are
#           tested with SEA against the same background   denovo.sea.tsv
#           compared with JASPAR by Tomtom                denovo_vs_known.tomtom.tsv
#         STREME's own E-value comes from a hold-out set and is the honest one
#         for a de novo motif. denovo.sea.tsv tests a motif on the sequences it
#         was found in, so it is optimistic (on a mock set a motif STREME gave
#         E = 1.3 came out of SEA at p = 5e-6); read it against the ctrl run.
#
# STEP 3  FIMO, every known motif across the whole named peaks. A site map,
#         not a test: at p < 1e-4, 879 motifs over a few kb give on the order of
#         a thousand hits by chance. ARC_15 keeps only the motifs that passed
#         enrichment in the matching set.
#
# -----------------------------------------------------------------------------
# WHY SEA RUNS IN TEXT MODE
# -----------------------------------------------------------------------------
#
# In at least one conda build of MEME 5.5.9 the HTML template for SEA is
# incomplete: sea --oc dies after "Template does not contain data section" and
# leaves an empty sea.tsv. The text mode (--text) does not touch the template
# and gives the same numbers. STEP 0 tests which kind of build this is and says
# so. On a broken build XSTREME still discovers motifs, but the SEA_PVALUE
# column of its own xstreme.tsv is not valid; denovo.sea.tsv replaces it.
#
# -----------------------------------------------------------------------------
# RERUNNING
# -----------------------------------------------------------------------------
#
# Every job leaves a .done marker. A resubmission skips what is done, unless
# the FASTA files are newer than the result (ARC_13 was rerun) or --force is
# given. Safe to resubmit after a timeout.
#
# SLURM copies this script to /var/spool/slurmd/job<id>/, so every path here is
# absolute.
#
# Jake Lehle, 2026-11
# =============================================================================

set -uo pipefail

# -----------------------------------------------------------------------------
# Cell 1: parameters
# -----------------------------------------------------------------------------

ANALYSIS_ROOT="${ARC_ANALYSIS_ROOT:-/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome_ANALYSIS}"
MOTIF_DB="${ARC_MOTIF_DB:-/master/jlehle/WORKING/REFS/Mmul8/jaspar_core_vertebrates.meme}"
CONDA_BASE="/master/jlehle/anaconda3"
MEME_ENV="${ARC_MEME_ENV:-meme_suite}"

SEED=20261116

# STEP 2: sets that get de novo discovery. Shell patterns against set_id.
XSTREME_SETS=(
  "ours__ALL_adjusted_2stage__*__up"
  "ours__ALL_adjusted_2stage__*__down"
  "vendor_sig__ALL_pooled__*__up"
  "vendor_sig__ALL_pooled__*__down"
)
XSTREME_ON_CONTROL=1      # also run the negative control through discovery
MEME_NMOTIFS=3            # MEME is the slow part: about 3 minutes a motif. 0 turns MEME off.
XSTREME_EVT=0.05          # XSTREME's E-value threshold for keeping a motif
TOMTOM_THRESH=0.05        # q-value for a de novo motif to be called similar to a JASPAR motif (plan, section 8)

# STEP 3
FIMO_P=1e-4

# Used only for the counts printed in the log. ARC_15 applies the real rule.
Q_SHOW=0.05

# -----------------------------------------------------------------------------
# Cell 2: arguments and plumbing
# -----------------------------------------------------------------------------

usage() { echo "usage: ARC_14_motif_run.sh <Brain|Colon> [--force] [--skip-sea] [--skip-xstreme] [--skip-fimo] [--no-trimmed]"; }
if [[ $# -lt 1 ]]; then usage; exit 2; fi
TISSUE="$1"; shift
case "${TISSUE}" in Brain|Colon) ;; *) echo "tissue must be Brain or Colon, got '${TISSUE}'"; exit 2 ;; esac
FORCE=0; DO_SEA=1; DO_XSTREME=1; DO_FIMO=1; RUN_TRIMMED=1
for a in "$@"; do
  case "$a" in
    --force) FORCE=1 ;;
    --skip-sea) DO_SEA=0 ;;
    --skip-xstreme) DO_XSTREME=0 ;;
    --skip-fimo) DO_FIMO=0 ;;
    --no-trimmed) RUN_TRIMMED=0 ;;
    *) echo "unrecognised argument: $a"; usage; exit 2 ;;
  esac
done

REG_DIR="${ANALYSIS_ROOT}/02_arc/13_motif_regions/${TISSUE}"
RUN_LIST="${REG_DIR}/motif_run_list_${TISSUE}.tsv"
NAMED_FA="${REG_DIR}/named_peaks_${TISSUE}.fa"
OUT_DIR="${ANALYSIS_ROOT}/02_arc/14_motif_run/${TISSUE}"
SEA_DIR="${OUT_DIR}/sea"
XS_DIR="${OUT_DIR}/xstreme"
FIMO_DIR="${OUT_DIR}/fimo"
TMP_DIR="${OUT_DIR}/tmp"
THREADS="${SLURM_CPUS_PER_TASK:-1}"

hdr()  { echo ""; printf '=%.0s' {1..76}; echo ""; echo "$1"; printf '=%.0s' {1..76}; echo ""; }
subh() { echo ""; echo "--- $1 ---"; }
ok()   { echo "  [ok]    $1"; }
wrn()  { echo "  [warn]  $1"; }
die()  { echo "  [FATAL] $1"; exit 1; }
# data rows of a MEME Suite TSV: not the header, not blank, not a # comment
tsv_rows() { awk -F'\t' 'NR > 1 && NF > 1 && $0 !~ /^#/ {n++} END {print n + 0}' "$1" 2>/dev/null || echo 0; }
# first N records of a FASTA file
fa_head() { awk -v n="$2" '/^>/ {k++} k <= n' "$1"; }
fa_count() { grep -c '^>' "$1" 2>/dev/null || echo 0; }

T_START=$(date +%s)
hdr "ARC_14_motif_run : ${TISSUE}"
echo "host:     $(hostname)   threads: ${THREADS}"
echo "started:  $(date '+%Y-%m-%d %H:%M:%S')"
echo "job:      ${SLURM_JOB_ID:-not under SLURM}"
echo "out:      ${OUT_DIR}"
echo "steps:    SEA $([[ ${DO_SEA} -eq 1 ]] && echo yes || echo skipped), XSTREME $([[ ${DO_XSTREME} -eq 1 ]] && echo yes || echo skipped), FIMO $([[ ${DO_FIMO} -eq 1 ]] && echo yes || echo skipped)$([[ ${FORCE} -eq 1 ]] && echo '   (--force: everything is redone)')"

if [[ "${ARC_SKIP_CONDA:-0}" != "1" ]]; then
  # shellcheck disable=SC1091
  set +u
  source "${CONDA_BASE}/bin/activate" "${MEME_ENV}" || die "could not activate ${MEME_ENV}"
  set -u
  export PATH="${CONDA_PREFIX}/bin:${PATH}"
fi

mkdir -p "${SEA_DIR}" "${XS_DIR}" "${FIMO_DIR}" "${TMP_DIR}" || die "cannot create ${OUT_DIR}"

# -----------------------------------------------------------------------------
# Cell 3: STEP 0, tools, inputs, and which kind of SEA build this is
# -----------------------------------------------------------------------------

hdr "Step 0: tools and inputs"

for b in sea xstreme streme meme tomtom fimo fasta-get-markov; do
  command -v "$b" >/dev/null 2>&1 || die "${b} is not on the PATH of environment ${MEME_ENV}"
done
echo "  env:      ${CONDA_DEFAULT_ENV:-unknown}"
echo "  sea:      $(command -v sea)   version $(sea --version 2>&1 | head -n 1)"
echo "  xstreme:  version $(xstreme --version 2>&1 | head -n 1)"
echo "  fimo:     version $(fimo --version 2>&1 | head -n 1)"

[[ -s "${MOTIF_DB}" ]] || die "motif file not found: ${MOTIF_DB}"
N_MOTIFS=$(grep -c '^MOTIF' "${MOTIF_DB}")
ok "motif file: ${MOTIF_DB}  (${N_MOTIFS} motifs)"
[[ -s "${RUN_LIST}" ]] || die "run list not found: ${RUN_LIST}
          Run the current ARC_13_motif_regions.R on ${TISSUE} first; older versions did not write it."

# The run list by column NAME, so a reordered or extended table still reads.
# One line per job input: set_id, n_fg_tested, n_bg, n_ctrl, match_status, balanced, fg, bg, ctrl
SETS_TSV="${TMP_DIR}/sets_to_run.tsv"
awk -F'\t' -v trimmed="${RUN_TRIMMED}" '
  NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i
            need = "set_id runnable match_status balanced n_fg_tested n_bg n_ctrl fg_fa bg_fa ctrl_fa"
            n = split(need, w, " ")
            for (i = 1; i <= n; i++) if (!(w[i] in c)) { print "MISSING_COLUMN " w[i]; exit }
            next }
  $c["runnable"] == "yes" && (trimmed == 1 || $c["match_status"] != "trimmed") {
    print $c["set_id"] "\t" $c["n_fg_tested"] "\t" $c["n_bg"] "\t" $c["n_ctrl"] "\t" $c["match_status"] "\t" $c["balanced"] "\t" $c["fg_fa"] "\t" $c["bg_fa"] "\t" $c["ctrl_fa"] }
' "${RUN_LIST}" > "${SETS_TSV}"
if grep -q '^MISSING_COLUMN' "${SETS_TSV}"; then
  die "the run list lacks a column: $(grep '^MISSING_COLUMN' "${SETS_TSV}" | head -n 1 | cut -d' ' -f2)"
fi
N_LISTED=$(( $(wc -l < "${RUN_LIST}") - 1 ))
N_SETS=$(wc -l < "${SETS_TSV}")
[[ "${N_SETS}" -gt 0 ]] || die "no runnable set in ${RUN_LIST}"
ok "run list: ${N_LISTED} sets, ${N_SETS} to run$([[ ${RUN_TRIMMED} -eq 0 ]] && echo ' (trimmed sets left out by --no-trimmed)')"

# Every FASTA file named must exist before anything is queued.
N_MISSING=0
while IFS=$'\t' read -r sid nfg nbg nct status bal fg bg ct; do
  for f in "$fg" "$bg" "$ct"; do
    if [[ ! -s "$f" ]]; then wrn "${sid}: missing or empty FASTA: ${f}"; N_MISSING=$((N_MISSING + 1)); fi
  done
done < "${SETS_TSV}"
[[ "${N_MISSING}" -eq 0 ]] || die "${N_MISSING} FASTA file(s) missing. Rerun ARC_13 on ${TISSUE}."
ok "all $((N_SETS * 3)) FASTA files are present"

# Which kind of build: can SEA write its directory output?
subh "SEA build check"
ST_DIR="${TMP_DIR}/sea_selftest"; rm -rf "${ST_DIR}"; mkdir -p "${ST_DIR}"
IFS=$'\t' read -r _sid _nfg _nbg _nct _st _bal ST_FG ST_BG _ct < "${SETS_TSV}"
fa_head "${ST_FG}" 60  > "${ST_DIR}/p.fa"
fa_head "${ST_BG}" 300 > "${ST_DIR}/n.fa"
sea --p "${ST_DIR}/p.fa" --n "${ST_DIR}/n.fa" --m "${MOTIF_DB}" --text --pvalue --thresh 1 --verbosity 1 \
    > "${ST_DIR}/text.tsv" 2> "${ST_DIR}/text.log"
ST_TEXT_ROWS=$(tsv_rows "${ST_DIR}/text.tsv")
sea --p "${ST_DIR}/p.fa" --n "${ST_DIR}/n.fa" --m "${MOTIF_DB}" --oc "${ST_DIR}/dir" --pvalue --thresh 1 --verbosity 1 \
    > "${ST_DIR}/dir.log" 2>&1
ST_DIR_ROWS=0; [[ -f "${ST_DIR}/dir/sea.tsv" ]] && ST_DIR_ROWS=$(tsv_rows "${ST_DIR}/dir/sea.tsv")
if [[ "${ST_TEXT_ROWS}" -lt 1 ]]; then
  echo "  ---- sea stderr ----"; head -n 20 "${ST_DIR}/text.log"
  die "SEA produced no result in text mode on a small test. Nothing below would work."
fi
ok "SEA text mode: ${ST_TEXT_ROWS} of ${N_MOTIFS} motifs reported on the test (all are requested)"
if [[ "${ST_TEXT_ROWS}" -lt "${N_MOTIFS}" ]]; then
  wrn "fewer rows than motifs: SEA leaves out a motif it cannot score. ARC_15 treats a missing motif as p = 1."
fi
SEA_HTML_OK=1
if [[ "${ST_DIR_ROWS}" -lt 1 ]]; then
  SEA_HTML_OK=0
  wrn "this build of SEA cannot write its HTML/directory output ($(grep -m1 -i 'template\|fatal' "${ST_DIR}/dir.log" || echo 'no result table'))."
  echo "          Not a problem for step 1, which uses text mode. In step 2 the SEA_PVALUE column of"
  echo "          XSTREME's own xstreme.tsv will not be valid; use denovo.sea.tsv, written beside it."
else
  ok "SEA directory output works in this build, so XSTREME's own tables are complete"
fi

export MOTIF_DB SEA_DIR XS_DIR SEED FORCE MEME_NMOTIFS XSTREME_EVT TOMTOM_THRESH

# -----------------------------------------------------------------------------
# Cell 4: STEP 1, SEA on every set
# -----------------------------------------------------------------------------

# One SEA job. Arguments: set_id role primary control
run_sea() {
  local sid="$1" role="$2" prim="$3" ctl="$4"
  local d="${SEA_DIR}/${sid}"
  local out="${d}/${role}.sea.tsv"
  mkdir -p "${d}"
  if [[ "${FORCE}" -eq 0 && -f "${out}.done" && -s "${out}" && ! "${prim}" -nt "${out}" && ! "${ctl}" -nt "${out}" ]]; then
    echo "    done already  ${sid}  ${role}"; return 0
  fi
  rm -f "${out}" "${out}.done"
  sea --p "${prim}" --n "${ctl}" --m "${MOTIF_DB}" --text --pvalue --thresh 1 --seed "${SEED}" --verbosity 1 \
      > "${out}.tmp" 2> "${d}/${role}.sea.log"
  local rc=$?
  local rows
  rows=$(awk -F'\t' 'NR > 1 && NF > 1 && $0 !~ /^#/ {n++} END {print n + 0}' "${out}.tmp")
  if [[ ${rc} -eq 0 && ${rows} -gt 0 ]]; then
    mv "${out}.tmp" "${out}"; touch "${out}.done"
    echo "    finished      ${sid}  ${role}  (${rows} motifs)"
  else
    echo "    FAILED        ${sid}  ${role}  (exit ${rc}, ${rows} rows; see ${d}/${role}.sea.log)"
    return 1
  fi
}
export -f run_sea

if [[ "${DO_SEA}" -eq 1 ]]; then
  hdr "Step 1: SEA, known motifs, ${N_SETS} sets x (foreground, negative control)"
  T0=$(date +%s)
  awk -F'\t' '{ print $1 "\tfg\t" $7 "\t" $8; print $1 "\tctrl\t" $9 "\t" $8 }' "${SETS_TSV}" > "${TMP_DIR}/sea_jobs.tsv"
  echo "  $(wc -l < "${TMP_DIR}/sea_jobs.tsv") jobs on ${THREADS} thread(s)"
  xargs -P "${THREADS}" -n 4 bash -c 'run_sea "$@"' _ < "${TMP_DIR}/sea_jobs.tsv"
  N_SEA_OK=$(find "${SEA_DIR}" -name '*.sea.tsv.done' | wc -l)
  echo "  $(( $(date +%s) - T0 )) s"
  if [[ "${N_SEA_OK}" -lt $((N_SETS * 2)) ]]; then
    wrn "${N_SEA_OK} of $((N_SETS * 2)) SEA jobs finished. The failed ones are named above; resubmitting retries only those."
  else
    ok "all ${N_SEA_OK} SEA jobs finished"
  fi
fi

# One long table of every SEA result, whether it was made in this run or an
# earlier one: set_id, role, then SEA's own columns.
SEA_ALL="${OUT_DIR}/sea_all_${TISSUE}.tsv"
SEA_SUM="${OUT_DIR}/sea_summary_${TISSUE}.tsv"
: > "${SEA_ALL}.tmp"
HEADER_DONE=0
while IFS=$'\t' read -r sid nfg nbg nct status bal fg bg ct; do
  for role in fg ctrl; do
    f="${SEA_DIR}/${sid}/${role}.sea.tsv"
    [[ -f "${f}.done" && -s "${f}" ]] || continue
    if [[ "${HEADER_DONE}" -eq 0 ]]; then
      printf 'set_id\trole\t%s\n' "$(head -n 1 "${f}")" >> "${SEA_ALL}.tmp"; HEADER_DONE=1
    fi
    awk -F'\t' -v s="${sid}" -v r="${role}" 'NR > 1 && NF > 1 && $0 !~ /^#/ { print s "\t" r "\t" $0 }' "${f}" >> "${SEA_ALL}.tmp"
  done
done < "${SETS_TSV}"
mv "${SEA_ALL}.tmp" "${SEA_ALL}"

if [[ "${HEADER_DONE}" -eq 1 ]]; then
  subh "SEA results"
  echo "  wrote ${SEA_ALL}  ($(( $(wc -l < "${SEA_ALL}") - 1 )) rows)"
  echo ""
  echo "  Counts only, at SEA's own q < ${Q_SHOW} within each set. 'ctrl' is the negative control"
  echo "  and should be 0. By chance alone about 1 set in 20 shows a control hit, and one chance"
  echo "  hit brings its motif family with it. More sets than that, or a control with many"
  echo "  unrelated motifs, says the background is off and the foreground hits of that set are"
  echo "  not to be read yet. 'both' = motifs at q < ${Q_SHOW} in fg and in ctrl."
  echo "  Top motifs are by p-value, with the enrichment ratio. '~' marks a trimmed set, '*' a"
  echo "  set whose background ARC_13 flagged as not balanced."
  echo ""
  # set_id role n_motifs n_q min_p top3
  awk -F'\t' -v q="${Q_SHOW}" '
    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
    { k = $c["set_id"] SUBSEP $c["role"]
      n[k]++
      if ($c["QVALUE"] + 0 < q) { nq[k]++; sig[k, $c["ID"]] = 1 }
      if (!(k in best) || $c["PVALUE"] + 0 < best[k]) best[k] = $c["PVALUE"] + 0
      if (cnt[k] < 3) { cnt[k]++
        top[k] = top[k] (top[k] == "" ? "" : ", ") ($c["ALT_ID"] == "" ? $c["ID"] : $c["ALT_ID"]) " (" $c["ENR_RATIO"] "x, p " $c["PVALUE"] ")" }
      ids[$c["set_id"], $c["ID"]] = 1; sets[$c["set_id"]] = 1 }
    END {
      for (s in sets) {
        nb = 0
        for (key in ids) { split(key, p, SUBSEP); if (p[1] == s && ((s SUBSEP "fg", p[2]) in sig) && ((s SUBSEP "ctrl", p[2]) in sig)) nb++ }
        kf = s SUBSEP "fg"; kc = s SUBSEP "ctrl"
        printf "%s\t%d\t%d\t%d\t%d\t%s\t%s\t%s\n", s, n[kf] + 0, nq[kf] + 0, nq[kc] + 0, nb,
               (kf in best ? best[kf] : "NA"), (kc in best ? best[kc] : "NA"), top[kf]
      } }' "${SEA_ALL}" > "${TMP_DIR}/sea_counts.tsv"
  printf 'set_id\tn_fg_tested\tn_bg\tmatch_status\tbalanced\tn_motifs\tn_q05_fg\tn_q05_ctrl\tn_q05_both\tmin_p_fg\tmin_p_ctrl\ttop_fg_motifs\n' > "${SEA_SUM}"
  printf '  %-54s %6s %7s %5s %5s %5s  %s\n' "set" "fg" "bg" "fg" "ctrl" "both" "top foreground motifs"
  printf '  %-54s %6s %7s %5s %5s %5s\n' "" "" "" "q<${Q_SHOW}" "q<${Q_SHOW}" ""
  N_CTRL_HIT=0
  while IFS=$'\t' read -r sid nfg nbg nct status bal fg bg ct; do
    line=$(awk -F'\t' -v s="${sid}" '$1 == s' "${TMP_DIR}/sea_counts.tsv")
    [[ -n "${line}" ]] || { printf '  %-54s %6s %7s  no SEA result\n' "${sid}" "${nfg}" "${nbg}"; continue; }
    IFS=$'\t' read -r _s nm qf qc qb pf pc top <<< "${line}"
    mark=""; [[ "${status}" == "trimmed" ]] && mark="~"; [[ "${bal}" != "yes" ]] && mark="${mark}*"
    printf '  %-54s %6s %7s %5s %5s %5s  %s\n' "${sid}${mark}" "${nfg}" "${nbg}" "${qf}" "${qc}" "${qb}" "${top}"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${sid}" "${nfg}" "${nbg}" "${status}" "${bal}" "${nm}" "${qf}" "${qc}" "${qb}" "${pf}" "${pc}" "${top}" >> "${SEA_SUM}"
    [[ "${qc}" -gt 0 ]] && N_CTRL_HIT=$((N_CTRL_HIT + 1))
  done < "${SETS_TSV}"
  echo ""
  echo "  wrote ${SEA_SUM}"
  if [[ "${N_CTRL_HIT}" -gt 0 ]]; then
    wrn "${N_CTRL_HIT} of ${N_SETS} set(s) have a motif at q < ${Q_SHOW} in the negative control (about $(( (N_SETS + 10) / 20 )) expected by chance)."
  else
    ok "no negative control has a motif at q < ${Q_SHOW}"
  fi
else
  wrn "no SEA result on disk yet"
fi

# -----------------------------------------------------------------------------
# Cell 5: STEP 2, XSTREME on the named sets
# -----------------------------------------------------------------------------

# One discovery job. Arguments: set_id role primary control
run_xstreme() {
  local sid="$1" role="$2" prim="$3" ctl="$4"
  local d="${XS_DIR}/${sid}/${role}"
  mkdir -p "${XS_DIR}/${sid}"
  if [[ "${FORCE}" -eq 0 && -f "${d}/.done" && ! "${prim}" -nt "${d}/.done" && ! "${ctl}" -nt "${d}/.done" ]]; then
    echo "    done already  ${sid}  ${role}"; return 0
  fi
  rm -rf "${d}"
  local t0; t0=$(date +%s)
  xstreme --p "${prim}" --n "${ctl}" --m "${MOTIF_DB}" --oc "${d}" --dna --evt "${XSTREME_EVT}" \
          --meme-nmotifs "${MEME_NMOTIFS}" --seed "${SEED}" --verbosity 1 > "${XS_DIR}/${sid}/${role}.xstreme.log" 2>&1
  local rc=$?
  local nmot=0
  [[ -s "${d}/combined.meme" ]] && nmot=$(grep -c '^MOTIF' "${d}/combined.meme")
  if [[ ${nmot} -gt 0 ]]; then
    # The de novo motifs against the same background, and against JASPAR.
    sea --p "${prim}" --n "${ctl}" --m "${d}/combined.meme" --text --pvalue --thresh 1 --seed "${SEED}" --verbosity 1 \
        > "${d}/denovo.sea.tsv" 2> "${d}/denovo.sea.log"
    tomtom -no-ssc -verbosity 1 -min-overlap 5 -dist ed -thresh "${TOMTOM_THRESH}" -text \
        "${d}/combined.meme" "${MOTIF_DB}" > "${d}/denovo_vs_known.tomtom.tsv" 2> "${d}/denovo.tomtom.log"
  fi
  if [[ -d "${d}" && ( -s "${d}/streme_out/streme.txt" || -s "${d}/combined.meme" ) ]]; then
    touch "${d}/.done"
    echo "    finished      ${sid}  ${role}  (${nmot} de novo motifs, $(( ($(date +%s) - t0) / 60 )) min, xstreme exit ${rc})"
  else
    echo "    FAILED        ${sid}  ${role}  (xstreme exit ${rc}; see ${XS_DIR}/${sid}/${role}.xstreme.log)"
    return 1
  fi
}
export -f run_xstreme

if [[ "${DO_XSTREME}" -eq 1 ]]; then
  hdr "Step 2: XSTREME, de novo motifs"
  : > "${TMP_DIR}/xstreme_jobs.tsv"
  while IFS=$'\t' read -r sid nfg nbg nct status bal fg bg ct; do
    for pat in "${XSTREME_SETS[@]}"; do
      # shellcheck disable=SC2053
      if [[ "${sid}" == ${pat} ]]; then
        printf '%s\tfg\t%s\t%s\n' "${sid}" "${fg}" "${bg}" >> "${TMP_DIR}/xstreme_jobs.tsv"
        [[ "${XSTREME_ON_CONTROL}" -eq 1 ]] && printf '%s\tctrl\t%s\t%s\n' "${sid}" "${ct}" "${bg}" >> "${TMP_DIR}/xstreme_jobs.tsv"
        break
      fi
    done
  done < "${SETS_TSV}"
  N_XS=$(wc -l < "${TMP_DIR}/xstreme_jobs.tsv")
  for pat in "${XSTREME_SETS[@]}"; do
    found=0
    while IFS=$'\t' read -r sid _rest; do
      # shellcheck disable=SC2053
      if [[ "${sid}" == ${pat} ]]; then found=1; break; fi
    done < "${SETS_TSV}"
    [[ "${found}" -eq 1 ]] || wrn "no runnable set matches '${pat}' (not in the run list, or not runnable)"
  done
  if [[ "${N_XS}" -eq 0 ]]; then
    wrn "nothing to run"
  else
    T0=$(date +%s)
    echo "  ${N_XS} jobs on ${THREADS} thread(s); MEME capped at ${MEME_NMOTIFS} motifs, STREME stops at E > ${XSTREME_EVT}"
    awk -F'\t' '{print "    " $1 "  " $2}' "${TMP_DIR}/xstreme_jobs.tsv"
    echo ""
    xargs -P "${THREADS}" -n 4 bash -c 'run_xstreme "$@"' _ < "${TMP_DIR}/xstreme_jobs.tsv"
    echo "  $(( ($(date +%s) - T0) / 60 )) min"

    subh "de novo motifs"
    echo "  E is the tool's E-value. STREME's comes from hold-out sequences and is the one to trust;"
    echo "  MEME's does not. E above ${XSTREME_EVT} is not significant: the tools list what they tried."
    echo "  'similar to' is the best Tomtom match in JASPAR at q < ${TOMTOM_THRESH}."
    echo "  The ctrl run is what discovery returns from non-significant peaks. A foreground motif"
    echo "  is only interesting if it is clearly beyond anything in its ctrl run."
    while IFS=$'\t' read -r sid role prim ctl; do
      d="${XS_DIR}/${sid}/${role}"
      echo ""
      echo "  ${sid}  [${role}]"
      if [[ ! -f "${d}/.done" ]]; then echo "    not finished"; continue; fi
      if [[ ! -s "${d}/combined.meme" ]]; then echo "    no de novo motif reported"; continue; fi
      awk -v tt="${d}/denovo_vs_known.tomtom.tsv" -v db="${MOTIF_DB}" \
          -v st="${d}/streme_out/streme.txt" -v mm="${d}/meme_out/meme.txt" '
        BEGIN {
          while ((getline l < db) > 0) if (l ~ /^MOTIF/) { split(l, f, " "); nm[f[2]] = (f[3] != "" ? f[3] : f[2]) }
          while ((getline l < tt) > 0) { n = split(l, f, "\t")
            if (n >= 6 && f[1] != "Query_ID" && !(f[1] in best))
              best[f[1]] = (f[2] in nm && nm[f[2]] != f[2] ? nm[f[2]] " [" f[2] "]" : f[2]) " (q " sprintf("%.2g", f[6]) ")" }
          id = ""
          while ((getline l < st) > 0) { n = split(l, f, " ")
            if (f[1] == "MOTIF") id = f[2]
            else if (id != "" && l ~ /nsites=/) { for (i = 1; i < n; i++) { if (f[i] == "nsites=") ns[id] = f[i + 1]; if (f[i] == "E=") ev[id] = f[i + 1] }; id = "" } }
          while ((getline l < mm) > 0) if (l ~ /^MOTIF/ && l ~ /E-value =/) { n = split(l, f, " "); id = f[2]
            for (i = 1; i < n - 1; i++) { if (f[i] == "sites" && f[i + 1] == "=") ns[id] = f[i + 2]; if (f[i] == "E-value" && f[i + 1] == "=") ev[id] = f[i + 2] } }
        }
        /^MOTIF/ { num = $2; alt = $3
          src = (alt ~ /-STREME-[0-9]+$/ ? "STREME" : (alt ~ /-MEME-[0-9]+$/ ? "MEME" : "?"))
          orig = alt; sub(/-(STREME|MEME)-[0-9]+$/, "", orig)
          printf "    %-6s %-24s sites %6s  E %-9s  similar to: %s\n", src, orig, (orig in ns ? ns[orig] : "?"),
                 (orig in ev ? ev[orig] : "?"), (num in best ? best[num] : "nothing in JASPAR") }' "${d}/combined.meme"
    done < "${TMP_DIR}/xstreme_jobs.tsv"
    if [[ "${SEA_HTML_OK}" -eq 0 ]]; then
      echo ""
      wrn "as found in step 0, ignore the SEA_PVALUE column of xstreme.tsv in this build; use denovo.sea.tsv."
    fi
  fi
fi

# -----------------------------------------------------------------------------
# Cell 6: STEP 3, FIMO site maps on the named peaks
# -----------------------------------------------------------------------------

if [[ "${DO_FIMO}" -eq 1 ]]; then
  hdr "Step 3: FIMO, known motif sites across the named peaks"
  if [[ ! -s "${NAMED_FA}" ]]; then
    wrn "no named peaks file for ${TISSUE} (${NAMED_FA}); step skipped"
  else
    FIMO_OUT="${FIMO_DIR}/named_peaks_${TISSUE}.fimo.tsv"
    BG0="${FIMO_DIR}/background_order0.txt"
    # Letter frequencies from the background regions of our own sets: the
    # sequence these peaks should be compared with, not a uniform 25% each.
    awk -F'\t' '$1 ~ /^ours__/ {print $8}' "${SETS_TSV}" | sort -u | xargs cat 2>/dev/null > "${TMP_DIR}/all_bg.fa"
    if [[ ! -s "${TMP_DIR}/all_bg.fa" ]]; then awk -F'\t' '{print $8}' "${SETS_TSV}" | sort -u | xargs cat > "${TMP_DIR}/all_bg.fa"; fi
    fasta-get-markov -m 0 -dna -nostatus -nosummary "${TMP_DIR}/all_bg.fa" "${BG0}" > /dev/null 2>&1
    rm -f "${TMP_DIR}/all_bg.fa"
    if [[ -s "${BG0}" ]]; then
      echo "  background letter frequencies: $(grep -v '^#' "${BG0}" | awk '{printf "%s %s  ", $1, $2}')"
      BF=(--bfile "${BG0}")
    else
      wrn "could not build the background model; FIMO falls back to its default"
      BF=()
    fi
    fimo --text --thresh "${FIMO_P}" "${BF[@]}" --verbosity 1 "${MOTIF_DB}" "${NAMED_FA}" > "${FIMO_OUT}" 2> "${FIMO_DIR}/fimo.log"
    FR=$(tsv_rows "${FIMO_OUT}")
    if [[ "${FR}" -gt 0 ]]; then
      BP=$(grep -v '^>' "${NAMED_FA}" | tr -d '\n' | wc -c)
      ok "${FR} sites at p < ${FIMO_P} in $(fa_count "${NAMED_FA}") peaks (${BP} bp) -> ${FIMO_OUT}"
      echo "  expected by chance alone: about $(awk -v b="${BP}" -v m="${N_MOTIFS}" -v p="${FIMO_P}" 'BEGIN {printf "%d", 2 * b * m * p}') (two strands x bp x motifs x p). A site map, not a test."
      echo ""
      printf '  %-62s %6s %8s\n' "peak" "sites" "motifs"
      awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
                  NF > 1 && $0 !~ /^#/ { n[$c["sequence_name"]]++; if (!(($c["sequence_name"], $c["motif_id"]) in s)) { s[$c["sequence_name"], $c["motif_id"]] = 1; m[$c["sequence_name"]]++ } }
                  END { for (k in n) printf "  %-62s %6d %8d\n", k, n[k], m[k] }' "${FIMO_OUT}" | sort
    else
      wrn "FIMO returned no site; see ${FIMO_DIR}/fimo.log"
    fi
  fi
fi

# -----------------------------------------------------------------------------
# Cell 7: manifest
# -----------------------------------------------------------------------------

rm -rf "${ST_DIR}"
{
  echo "ARC_14_motif_run manifest"
  echo "tissue:        ${TISSUE}"
  echo "written:       $(date '+%Y-%m-%d %H:%M:%S')"
  echo "MEME Suite:    $(sea --version 2>&1 | head -n 1)   environment ${CONDA_DEFAULT_ENV:-unknown}"
  echo "motif file:    ${MOTIF_DB}  (${N_MOTIFS} motifs)"
  echo "run list:      ${RUN_LIST}  (${N_SETS} sets run; trimmed sets $([[ ${RUN_TRIMMED} -eq 1 ]] && echo included || echo excluded))"
  echo "SEA:           sea --p <fg or ctrl> --n <bg> --m <motifs> --text --pvalue --thresh 1 --seed ${SEED}"
  echo "               every motif written; 10% hold-out and order-2 background from the control are SEA defaults"
  echo "               sea/<set_id>/{fg,ctrl}.sea.tsv ; all of them in sea_all_${TISSUE}.tsv"
  echo "SEA HTML:      $([[ ${SEA_HTML_OK} -eq 1 ]] && echo 'works in this build' || echo 'BROKEN in this build; xstreme.tsv SEA_PVALUE not valid, use denovo.sea.tsv')"
  echo "XSTREME:       sets ${XSTREME_SETS[*]}"
  echo "               --evt ${XSTREME_EVT} --meme-nmotifs ${MEME_NMOTIFS} --seed ${SEED}; control run $([[ ${XSTREME_ON_CONTROL} -eq 1 ]] && echo yes || echo no)"
  echo "               xstreme/<set_id>/{fg,ctrl}/ with denovo.sea.tsv and denovo_vs_known.tomtom.tsv"
  echo "FIMO:          --text --thresh ${FIMO_P}, order-0 background from our background regions"
  echo "               fimo/named_peaks_${TISSUE}.fimo.tsv"
} > "${OUT_DIR}/MANIFEST_${TISSUE}.txt"

hdr "Done"
echo "  elapsed: $(( ($(date +%s) - T_START) / 60 )) min"
echo "  output:  ${OUT_DIR}"
echo ""
echo "  Nothing above is a finding yet. ARC_15 applies the rule: a motif counts when it passes"
echo "  in the foreground, not in the negative control, after adjusting across sets, and its"
echo "  factor is expressed in the cell type."
