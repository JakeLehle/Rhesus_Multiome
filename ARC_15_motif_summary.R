#!/usr/bin/env Rscript
# =============================================================================
# ARC_15_motif_summary.R  <Brain|Colon>  [--no-expression]  [--no-figure]
#
# Turns the SEA tables from ARC_14 into the motif summary: which motifs count
# in which set, collapsed to families, with the TF's expression beside them.
# It applies the reading rules agreed on 2026-11-16 and writes the tables the
# write-up and ARC_16 use. It runs no new statistics on the peaks.
#
#   sbatch --job-name=arc15_brain --partition=normal --cpus-per-task=2 --mem=64G \
#          --time=01:00:00 \
#          --output=/master/jlehle/WORKING/LOGS/arc15_summary_Brain_%j.out \
#          --wrap="source /master/jlehle/anaconda3/bin/activate multiome_R && \
#                  Rscript /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_15_motif_summary.R Brain"
#
# READS   02_arc/14_motif_run/<tissue>/sea_all_<tissue>.tsv
#         02_arc/13_motif_regions/<tissue>/motif_sets_<tissue>.csv
#         /master/jlehle/WORKING/REFS/Mmul8/jaspar_core_vertebrates.meme
#         02_arc/04_objects/<tissue>/seurat_<tissue>_rebuilt.rds   (RNA, for the expression label)
#         /master/jlehle/WORKING/REFS/Mmul8/ensmmug_to_symbol.tsv
# WRITES  only into 02_arc/15_motif_summary/<tissue>/
#           motif_results_long_<tissue>.csv    every set x motif, every column below
#           motif_reported_<tissue>.csv        the rows that count
#           motif_families_<tissue>.csv        reported motifs collapsed to families, per set
#           motif_family_recurrence_<tissue>.csv   family x direction, where it recurs
#           motif_sets_summary_<tissue>.csv    one row per set
#           score_motifs_<tissue>.csv          the motifs ARC_16 scores per animal
#           motif_trends_<tissue>.pdf / .png   one figure of the trends
#
# -----------------------------------------------------------------------------
# THE RULES
# -----------------------------------------------------------------------------
#
# A motif is REPORTED in a set when all of these hold:
#   1  q < 0.05 after adjusting across every set of the same source and tier
#      (q_tier). SEA's own q is within one set; with 64 sets that is not enough.
#      A motif missing from a SEA table is taken as p = 1.
#   2  it is not significant in that set's negative control (in_ctrl), and no
#      motif of its family is (ctrl_family_hit). One chance hit in a control
#      brings its family with it, so the family is what is excluded.
#
# Added beside it, without dropping anything:
#   both_directions   the motif, or its family, is reported in the up AND the
#                     down set of the same cell type. Called peaks are noisier
#                     peaks than the p > 0.5 background, and matching does not
#                     remove that, so a both-direction motif is read as a
#                     variable-peak signal, not a treatment direction.
#   family            see below.
#   tf_expression     expressed / not expressed / unknown in that cell type.
#                     A heterodimer needs every partner. "unknown" = a partner
#                     has no gene name in Mmul8 (JUN and the AP-1 heterodimers
#                     among them). A label, never a filter.
#   set_caution       what the set is: composition (bulk), uncalibrated model,
#                     vendor cell-level, pooled across cell types, trimmed,
#                     not balanced.
#   headline          our per-animal sets except bulk and the blocked model.
#                     These are the sets the trends are read from.
#
# FAMILIES are assigned from the TF NAME by the rules in Cell 1 (structural
# class: AP-1, RFX, SOX, nuclear receptor and so on). The JASPAR MEME file
# carries no family field. A name the rules do not cover is its own family.
# This is a display grouping so one binding preference is not counted many
# times; it is not a matrix-similarity clustering.
#
# WHAT THIS DOES NOT SHOW
#   That treatment produced an enrichment. SEA counts peaks; the experiment has
#   eight libraries. ARC_16 takes the motifs listed in score_motifs and asks the
#   per-animal question.
#
# Jake Lehle, 2026-11
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})

# -----------------------------------------------------------------------------
# Cell 1: parameters
# -----------------------------------------------------------------------------

ANALYSIS_ROOT <- "/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome_ANALYSIS"
OBJ_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "04_objects")
REG_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "13_motif_regions")
RUN_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "14_motif_run")
OUT_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "15_motif_summary")
MOTIF_DB   <- "/master/jlehle/WORKING/REFS/Mmul8/jaspar_core_vertebrates.meme"
XWALK_TSV  <- "/master/jlehle/WORKING/REFS/Mmul8/ensmmug_to_symbol.tsv"

Q_REPORT      <- 0.05      # q_tier below this, rule 1
Q_CTRL        <- 0.05      # negative control, within-set q below this = a control hit
EXPR_MIN_PCT  <- 0.10      # TF detected in at least this share of the cell type's cells = "expressed"
EXPR_MIN_CELLS <- 20L      # a cell type needs this many cells for an expression label

HEADLINE_EXCLUDE <- c("ALL_bulk", "ALL_adjusted")   # our sets not read as trends
SCORE_MAX_FAMILIES <- 12L  # families handed to ARC_16, best first
POSITIVE_CONTROL <- list(set_pattern = "^ours__ALL_bulk__.*__down$", family = "SOX")

# Family rules: first match wins, tested on the upper-case TF name.
FAMILY_RULES <- c(
  "CTCF"                 = "^CTCFL?$",
  "AP-1"                 = "^(FOS|FOSB|FOSL[12]|JUN|JUNB|JUND|BATF3?|ATF3|BACH[12]|NFE2|NFE2L[123])$",
  "MAF"                  = "^(MAF[ABFGK]?|NRL)$",
  "CREB/ATF"             = "^(CREB[0-9A-Z]*|CREM|ATF[124567]|XBP1)$",
  "C/EBP and PAR bZIP"   = "^(CEBP[A-Z]|DBP|HLF|TEF|NFIL3|DDIT3)$",
  "RFX"                  = "^RFX[0-9]+$",
  "SOX"                  = "^(SOX[0-9]+|SRY)$",
  "ROR/REV-ERB"          = "^(ROR[ABC]|NR1D[12])$",
  "Nuclear receptor"     = "^(NR[0-9][A-Z][0-9]+|THR[AB]|RAR[ABG]|RXR[ABG]|ESR[12]|ESRR[ABG]|PPAR[ADG]|VDR|HNF4[AG]|PGR|AR)$",
  "TALE homeobox"        = "^(PKNOX[12]|PBX[1234]|MEIS[123]|TGIF[12])$",
  "MEF2"                 = "^MEF2[ABCD]$",
  "ETS"                  = "^(ETV[1-7]|ELF[1-5]|ELK[134]|ERG|FLI1|FEV|ETS[12]|GABPA|EHF|ERF|SPI1|SPIB|SPIC|SPDEF)$",
  "KLF/SP"               = "^(KLF[0-9]+|SP[1-9])$",
  "E2F"                  = "^(E2F[1-8]|TFDP1)$",
  "GC-box zinc finger"   = "^(EGR[1-4]|WT1|ZNF281|ZNF148|PATZ1|MAZ|VEZF1|ZBTB14|PLAG1|PLAGL[12]|ZNF740)$",
  "bHLH"                 = "^(TCF3|TCF4|TCF12|NEUROD[1-6]|NEUROG[123]|ATOH[17]|ASCL[12]|MYOD1|MYOG|MYF[56]|TWIST[12]|HAND[12]|OLIG[123]|BHLH[A-Z][0-9]+|NHLH[12]|TAL[12]|MSGN1|MESP[12]|FIGLA|PTF1A|TFAP4|MYC|MYCN|MAX|MXI1|MNT|MLX[A-Z]*|USF[12]|TFE[3BC]|MITF|SREBF[12]|HES[1-7]|HEY[12L]|CLOCK|ARNT[2L]*|BMAL1|NPAS[1-4]|HIF1A|EPAS1|AHR|ID[1-4])$",
  "Forkhead"             = "^FOX[A-Z][0-9]+$",
  "SNAI/ZEB"             = "^(SNAI[123]|ZEB[12])$",
  "T-box"                = "^(TBX[0-9]+|TBR1|EOMES|MGA|TBXT)$",
  "GATA"                 = "^GATA[1-6]$",
  "RUNX"                 = "^RUNX[123]$",
  "NFI"                  = "^NFI[ABCX]$",
  "NF-kB/REL"            = "^(NFKB[12]|REL[AB]?)$",
  "STAT"                 = "^STAT[1-6][AB]?$",
  "IRF"                  = "^IRF[1-9]$",
  "TEAD"                 = "^TEAD[1-4]$",
  "SMAD"                 = "^SMAD[1-9]$",
  "NFY"                  = "^NFY[ABC]$",
  "TCF/LEF"              = "^(TCF7|TCF7L[12]|LEF1)$",
  "ONECUT/CUX"           = "^(ONECUT[123]|CUX[12])$",
  "POU"                  = "^POU[1-6]F[1-4]$",
  "Homeobox"             = "^(HOX[A-D][0-9]+|CDX[124]|DLX[1-6]|LHX[1-9]|LMX1[AB]|NKX[0-9]-[0-9]+|PAX[1-9]|PITX[123]|OTX[12]|GSX[12]|BSX|VAX[12]|EMX[12]|EN[12]|MSX[123]|ISX|ISL[12]|MNX1|SIX[1-6]|PDX1|DRGX|ALX[134]|PRRX[12]|ARX|GBX[12]|HMX[123]|NOTO|SHOX2?|UNCX|VSX[12]|ESX1|RAX2?|PHOX2[AB]|MEOX[12]|BARX[12]|BARHL[12]|HESX1|LBX[12]|TLX[123]|EVX[12]|GSC2?|MIXL1|NANOG|DUX[A4]*|CRX|PROP1|HNF1[AB])$",
  "C2H2 zinc finger"     = "^(ZNF[0-9]+|ZSCAN[0-9]+|ZKSCAN[0-9]+|ZBTB[0-9]+[A-Z]?|ZFP[0-9]+|ZIC[1-5]|PRDM[0-9]+|YY[12]|ZFX|GLI[123]|GLIS[123]|OSR[12]|SCRT[12]|INSM1|BNC2|MSANTD3)$"
)

# Display labels for the tokens that are not cell types. Cell types take the
# object's own celltype_display where it is available.
ALL_LABELS <- c(ALL_adjusted_2stage = "Across cell types",
                ALL_bulk = "Bulk (composition)",
                ALL_adjusted = "Blocked model (uncalibrated)",
                ALL_pooled = "Vendor pooled")
GROUP_LABELS <- c(THCCBD = "THC/CBD", VEH = "VEH", Pre = "Pre-infection")

# Figure. Hex colours, all text between 28 and 34 pt, PDF and PNG at 300 DPI.
FIG_TEXT   <- 28
FIG_TITLE  <- 32
FIG_LOW    <- "#FDDBC7"
FIG_HIGH   <- "#B2182B"
FIG_GRID   <- "#D9D9D9"
FIG_MAX_FAMILIES <- 20L
FIG_DPI    <- 300

# -----------------------------------------------------------------------------
# Cell 2: arguments and plumbing
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: ARC_15_motif_summary.R <Brain|Colon> [--no-expression] [--no-figure]")
TISSUE <- args[1]
if (!TISSUE %in% c("Brain", "Colon")) stop("tissue must be Brain or Colon")
.unk <- setdiff(args[-1], c("--no-expression", "--no-figure"))
if (length(.unk)) stop("unrecognised argument(s): ", paste(.unk, collapse = ", "))
DO_EXPR <- !("--no-expression" %in% args)
DO_FIG  <- !("--no-figure" %in% args)

say  <- function(...) cat(paste0(..., "\n"))
hdr  <- function(x) { say(""); say(strrep("=", 76)); say(x); say(strrep("=", 76)) }
subh <- function(x) { say(""); say(paste0("--- ", x, " ---")) }
ok   <- function(x) say(paste0("  [ok]    ", x))
wrn  <- function(x) say(paste0("  [warn]  ", x))
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
fmt_p <- function(x) ifelse(is.na(x), "NA", formatC(x, format = "e", digits = 1))

OUT_DIR <- file.path(OUT_ROOT, TISSUE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dump_csv <- function(dt, stem) {
  p <- file.path(OUT_DIR, paste0(stem, "_", TISSUE, ".csv"))
  fwrite(dt, p)
  say(sprintf("    wrote %s  (%s rows)", p, fmt_n(nrow(dt))))
  invisible(p)
}

t_start <- Sys.time()
hdr(paste0("ARC_15_motif_summary : ", TISSUE))
say(paste0("started:  ", format(t_start, "%Y-%m-%d %H:%M:%S")))
say(paste0("out:      ", OUT_DIR))
say(sprintf("rule:     q across sets of one source and tier < %.2f, and no control hit in the motif's family", Q_REPORT))

# -----------------------------------------------------------------------------
# Cell 3: Phase 1, the SEA tables, the set list and the motif names
# -----------------------------------------------------------------------------

hdr("Phase 1: inputs")

sea_path <- file.path(RUN_ROOT, TISSUE, paste0("sea_all_", TISSUE, ".tsv"))
man_path <- file.path(REG_ROOT, TISSUE, paste0("motif_sets_", TISSUE, ".csv"))
for (f in c(sea_path, man_path, MOTIF_DB)) if (!file.exists(f)) stop("not found: ", f)

ml <- grep("^MOTIF", readLines(MOTIF_DB, warn = FALSE), value = TRUE)
fld <- strsplit(trimws(ml), "[[:space:]]+")
MOT <- data.table(
  motif_id = vapply(fld, function(z) z[2], character(1)),
  motif_name = vapply(fld, function(z) if (length(z) >= 3) z[3] else z[2], character(1)))
MOT[, tf_name := trimws(gsub("\\(.*\\)", "", base::sub("^MA[0-9]+\\.[0-9]+\\.", "", motif_name)))]
if (anyDuplicated(MOT$motif_id)) stop("duplicated motif ids in ", MOTIF_DB)
ok(sprintf("%s motifs in %s", fmt_n(nrow(MOT)), MOTIF_DB))

# Family from the name. A heterodimer takes the family of each partner.
family_of_one <- function(nm) {
  for (i in seq_along(FAMILY_RULES)) if (grepl(FAMILY_RULES[[i]], nm)) return(names(FAMILY_RULES)[i])
  nm
}
family_of <- function(tf) {
  vapply(strsplit(toupper(tf), "::", fixed = TRUE), function(p) {
    paste(unique(vapply(p, family_of_one, character(1))), collapse = "::")
  }, character(1))
}
MOT[, family := family_of(tf_name)]
MOT[, family_by_rule := vapply(strsplit(toupper(tf_name), "::", fixed = TRUE), function(p)
  all(vapply(p, function(x) any(vapply(FAMILY_RULES, function(r) grepl(r, x), logical(1))), logical(1))),
  logical(1))]
say(sprintf("  families: %s motifs placed by a rule, %s keep their own name; %s distinct families",
            fmt_n(sum(MOT$family_by_rule)), fmt_n(sum(!MOT$family_by_rule)), fmt_n(uniqueN(MOT$family))))

S <- fread(sea_path, sep = "\t", quote = "", header = TRUE)
need <- c("set_id", "role", "ID", "ENR_RATIO", "PVALUE", "LOG_PVALUE")
if (length(setdiff(need, names(S)))) stop("sea_all lacks column(s): ", paste(setdiff(need, names(S)), collapse = ", "))
pct_cols <- grep("%", names(S), value = TRUE)
if (all(c("TP%", "FP%") %in% names(S))) setnames(S, c("TP%", "FP%"), c("tp_pct", "fp_pct"))
for (cl in c("tp_pct", "fp_pct")) if (!cl %in% names(S)) S[, (cl) := NA_real_]
S <- S[, .(set_id, role, motif_id = as.character(ID), enr_ratio = as.numeric(ENR_RATIO),
           tp_pct = as.numeric(tp_pct), fp_pct = as.numeric(fp_pct),
           p = pmin(1, exp(as.numeric(LOG_PVALUE))), sea_p_text = as.character(PVALUE))]
if (anyNA(S$p)) S[is.na(p), p := suppressWarnings(as.numeric(sea_p_text))]
S[, sea_p_text := NULL]
unk_m <- setdiff(unique(S$motif_id), MOT$motif_id)
if (length(unk_m)) wrn(sprintf("%d motif id(s) in the SEA table are not in the motif file and are dropped", length(unk_m)))
S <- S[motif_id %in% MOT$motif_id]
ok(sprintf("%s SEA rows: %s sets x %s", fmt_n(nrow(S)), fmt_n(uniqueN(S$set_id)),
           paste(sort(unique(S$role)), collapse = " / ")))

MAN <- fread(man_path)
MAN <- MAN[set_id %in% unique(S$set_id)]
miss_set <- setdiff(unique(S$set_id), MAN$set_id)
if (length(miss_set)) stop("set(s) in the SEA table but not in motif_sets: ", paste(head(miss_set, 5), collapse = ", "),
                           "\n  ARC_13 and ARC_14 outputs are out of step; rerun ARC_14.")
for (cl in c("match_status", "balanced")) if (!cl %in% names(MAN)) MAN[, (cl) := NA]
if (!"higher_in" %in% names(MAN)) MAN[, higher_in := NA_character_]
if (!"fg_kept_frac" %in% names(MAN)) MAN[, fg_kept_frac := NA_real_]
MAN[, tier_group := paste0(source, "_tier", tier)]
MAN[, headline := source == "ours" & !(celltype %in% HEADLINE_EXCLUDE)]
MAN[, set_caution := {
  z <- character(0)
  if (celltype == "ALL_bulk") z <- c(z, "composition: cell-type mix differs between the groups")
  if (celltype == "ALL_adjusted") z <- c(z, "uncalibrated model")
  if (source != "ours") z <- c(z, "vendor, cell-level")
  if (source != "ours" && celltype == "ALL_pooled" && source == "vendor_all") z <- c(z, "pooled across cell types, background not matched by cell type")
  if (identical(as.character(match_status), "trimmed")) z <- c(z, sprintf("trimmed: %.0f%% of the foreground tested", 100 * fg_kept_frac))
  if (identical(as.logical(balanced), FALSE)) z <- c(z, "background not balanced")
  paste(z, collapse = "; ")
}, by = set_id]
say(sprintf("  %s sets with results: %s headline, %s other ours, %s vendor", nrow(MAN), sum(MAN$headline),
            sum(MAN$source == "ours" & !MAN$headline), sum(MAN$source != "ours")))

# -----------------------------------------------------------------------------
# Cell 4: Phase 2, the full grid, adjustment, control and direction flags
# -----------------------------------------------------------------------------

hdr("Phase 2: adjustment across sets, negative control, direction")

grid <- CJ(set_id = MAN$set_id, motif_id = MOT$motif_id, sorted = FALSE)
fgd <- S[role == "fg", .(set_id, motif_id, p, enr_ratio, tp_pct, fp_pct)]
ctd <- S[role == "ctrl", .(set_id, motif_id, p_ctrl = p, enr_ratio_ctrl = enr_ratio)]
R <- merge(grid, fgd, by = c("set_id", "motif_id"), all.x = TRUE, sort = FALSE)
R <- merge(R, ctd, by = c("set_id", "motif_id"), all.x = TRUE, sort = FALSE)
n_fill <- sum(is.na(R$p)); n_fill_c <- sum(is.na(R$p_ctrl))
R[is.na(p), p := 1]
R[is.na(p_ctrl), p_ctrl := 1]
if (n_fill + n_fill_c > 0) say(sprintf("  motifs absent from a SEA table, set to p = 1: %s foreground, %s control",
                                       fmt_n(n_fill), fmt_n(n_fill_c)))
R <- merge(R, MAN[, .(set_id, source, tier, tier_group, celltype, contrast, direction, headline,
                      n_fg_tested, n_bg, match_status, set_caution)], by = "set_id", sort = FALSE)
R <- merge(R, MOT[, .(motif_id, motif_name, tf_name, family)], by = "motif_id", sort = FALSE)

R[, q_set := stats::p.adjust(p, "BH"), by = set_id]
R[, q_tier := stats::p.adjust(p, "BH"), by = tier_group]
R[, q_ctrl_set := stats::p.adjust(p_ctrl, "BH"), by = set_id]
R[, in_ctrl := q_ctrl_set < Q_CTRL]
R[, ctrl_family_hit := any(in_ctrl), by = .(set_id, family)]
R[, reported := q_tier < Q_REPORT & !in_ctrl & !ctrl_family_hit]

# Both directions: the same motif, or the same family, reported up and down in
# one cell type of one source.
R[, pair_key := paste(source, celltype, contrast, sep = "|")]
R[, both_directions_motif := reported & uniqueN(direction[reported]) > 1L, by = .(pair_key, motif_id)]
R[, both_directions_family := reported & uniqueN(direction[reported]) > 1L, by = .(pair_key, family)]

tg <- R[, .(sets = uniqueN(set_id), tests = .N, sea_q_set = sum(q_set < Q_REPORT),
            q_tier_pass = sum(q_tier < Q_REPORT), lost_to_control = sum(q_tier < Q_REPORT & !reported),
            reported = sum(reported)), by = tier_group][order(tier_group)]
say(sprintf("  %-18s %5s %8s %12s %12s %10s %9s", "source and tier", "sets", "tests", "q in set", "q across", "to control", "reported"))
for (i in seq_len(nrow(tg))) say(sprintf("  %-18s %5d %8s %12s %12s %10s %9s", tg$tier_group[i], tg$sets[i], fmt_n(tg$tests[i]),
                                         fmt_n(tg$sea_q_set[i]), fmt_n(tg$q_tier_pass[i]),
                                         fmt_n(tg$lost_to_control[i]), fmt_n(tg$reported[i])))
cs <- R[, .(ctrl_n = sum(in_ctrl)), by = set_id][ctrl_n > 0]
if (nrow(cs)) {
  wrn(sprintf("%d of %d set(s) have a control hit (about %d expected by chance):", nrow(cs), nrow(MAN), round(nrow(MAN) / 20)))
  for (i in seq_len(nrow(cs))) say(sprintf("          %-56s %d motif(s): %s", cs$set_id[i], cs$ctrl_n[i],
        paste(head(R[set_id == cs$set_id[i] & in_ctrl == TRUE][order(p_ctrl), motif_name], 5), collapse = ", ")))
} else ok("no set has a control hit")

# -----------------------------------------------------------------------------
# Cell 5: Phase 3, TF expression label
# -----------------------------------------------------------------------------

hdr("Phase 3: TF expression in each cell type")

R[, `:=`(tf_expression = "unknown", tf_min_detect = NA_real_)]
LAB <- character(0)
EXPR_OK <- FALSE
if (!DO_EXPR) {
  wrn("--no-expression: every label stays 'unknown'")
} else tryCatch({
  suppressPackageStartupMessages({ library(Seurat) })
  rds <- file.path(OBJ_ROOT, TISSUE, paste0("seurat_", TISSUE, "_rebuilt.rds"))
  if (!file.exists(rds)) stop("not found: ", rds)
  say(paste0("  reading ", rds))
  obj <- readRDS(rds)
  md <- as.data.table(obj@meta.data, keep.rownames = "cell")
  md[, celltype := as.character(celltype)]
  if ("celltype_display" %in% names(md)) {
    lt <- unique(md[, .(celltype, celltype_display = as.character(celltype_display))])
    LAB <- setNames(lt$celltype_display, lt$celltype)
  }
  rna <- GetAssayData(obj, assay = "RNA", layer = "counts")
  if (!inherits(rna, "dgCMatrix")) rna <- as(rna, "CsparseMatrix")
  rm(obj); invisible(gc(FALSE))

  # symbol -> RNA feature: the features' own names first, then the crosswalk for
  # features that are only an Ensembl id. Same logic as ARC_09 Phase 8.
  rna_names <- rownames(rna)
  sym2feat <- setNames(rna_names, toupper(rna_names))
  sym2feat <- sym2feat[!duplicated(names(sym2feat))]
  if (file.exists(XWALK_TSV) && file.info(XWALK_TSV)$size > 0) {
    xw <- fread(XWALK_TSV, header = FALSE, sep = "\t", quote = "")
    if (ncol(xw) >= 2) {
      setnames(xw, 1:2, c("gene_id", "symbol"))
      xw[, gene_id := base::sub("\\..*$", "", gene_id)]
      xw <- xw[gene_id %in% rna_names & nzchar(symbol) & !grepl("^ENSMMUG", symbol)]
      xw <- xw[!toupper(symbol) %in% names(sym2feat)]
      xw <- xw[!duplicated(toupper(symbol))]
      sym2feat <- c(sym2feat, setNames(xw$gene_id, toupper(xw$symbol)))
    }
  } else wrn(paste0("no crosswalk at ", XWALK_TSV, "; GTF symbols only"))
  parts <- strsplit(toupper(MOT$tf_name), "::", fixed = TRUE)
  names(parts) <- MOT$motif_id
  MOT[, tf_resolved := vapply(parts, function(p) all(p %in% names(sym2feat)), logical(1))]
  say(sprintf("  %s of %s motifs have every partner named in the RNA assay; the rest are 'unknown'",
              fmt_n(sum(MOT$tf_resolved)), fmt_n(nrow(MOT))))
  feats <- unique(unname(sym2feat[intersect(unique(unlist(parts)), names(sym2feat))]))

  # Detection fraction of every TF feature in every cell type, and in all cells.
  cells_ok <- intersect(md$cell, colnames(rna))
  md <- md[cell %in% cells_ok]
  sub <- rna[feats, md$cell, drop = FALSE]
  sub@x <- as.numeric(sub@x > 0)
  cts <- md[, .N, by = celltype][N >= EXPR_MIN_CELLS, celltype]
  DET <- vapply(cts, function(ct) as.numeric(Matrix::rowSums(sub[, md$celltype == ct, drop = FALSE])) / sum(md$celltype == ct),
                numeric(length(feats)))
  DET <- cbind(DET, `__ALL__` = as.numeric(Matrix::rowSums(sub)) / ncol(sub))
  rownames(DET) <- feats
  rm(rna, sub); invisible(gc(FALSE))

  # One label per (motif, cell type column). ALL_* and ALL_pooled use all cells.
  col_of <- function(ct) ifelse(ct %in% colnames(DET), ct, ifelse(grepl("^ALL_", ct), "__ALL__", NA_character_))
  lab_tab <- unique(R[, .(motif_id, celltype)])
  lab_tab[, dcol := col_of(celltype)]
  lab_tab[, tf_min_detect := mapply(function(m, dc) {
    p <- parts[[m]]
    if (is.na(dc) || !all(p %in% names(sym2feat))) return(NA_real_)
    min(DET[unname(sym2feat[p]), dc])
  }, motif_id, dcol, USE.NAMES = FALSE)]
  lab_tab[, tf_expression := fifelse(is.na(tf_min_detect), "unknown",
                              fifelse(tf_min_detect >= EXPR_MIN_PCT, "expressed", "not expressed"))]
  R[, c("tf_expression", "tf_min_detect") := NULL]
  R <- merge(R, lab_tab[, .(motif_id, celltype, tf_expression, tf_min_detect)], by = c("motif_id", "celltype"), sort = FALSE)
  EXPR_OK <- TRUE
  ok(sprintf("label at %.0f%% detection, cell types with at least %d cells; across-cell-types sets use all cells",
             100 * EXPR_MIN_PCT, EXPR_MIN_CELLS))
}, error = function(e) wrn(paste0("expression label not computed, every label stays 'unknown': ", conditionMessage(e))))

disp <- function(ct) {
  out <- ifelse(ct %in% names(ALL_LABELS), ALL_LABELS[ct], ifelse(ct %in% names(LAB), LAB[ct], gsub("_", "-", ct)))
  unname(out)
}
R[, celltype_display := disp(celltype)]

# -----------------------------------------------------------------------------
# Cell 6: Phase 4, tables
# -----------------------------------------------------------------------------

hdr("Phase 4: tables")

setorder(R, set_id, p)
long_cols <- c("set_id", "source", "tier", "celltype", "celltype_display", "contrast", "direction", "headline",
               "motif_id", "motif_name", "family", "enr_ratio", "tp_pct", "fp_pct", "p", "q_set", "q_tier",
               "p_ctrl", "q_ctrl_set", "in_ctrl", "ctrl_family_hit", "reported", "both_directions_motif",
               "both_directions_family", "tf_expression", "tf_min_detect", "n_fg_tested", "n_bg",
               "match_status", "set_caution")
dump_csv(R[, ..long_cols], "motif_results_long")
REP <- R[reported == TRUE, ..long_cols]
dump_csv(REP, "motif_reported")

# Families per set: how many motifs, the best one, and what the TFs' expression says.
FAM <- R[reported == TRUE, {
  o <- order(p)
  .(n_motifs = .N, best_motif = motif_name[o[1]], best_motif_id = motif_id[o[1]], best_p = p[o[1]],
    best_q_tier = q_tier[o[1]], best_enr_ratio = enr_ratio[o[1]],
    median_enr_ratio = stats::median(enr_ratio, na.rm = TRUE),
    n_expressed = sum(tf_expression == "expressed"), n_not_expressed = sum(tf_expression == "not expressed"),
    n_unknown = sum(tf_expression == "unknown"),
    expressed_motifs = paste(head(motif_name[o][tf_expression[o] == "expressed"], 6), collapse = ", "),
    both_directions = any(both_directions_family))
}, by = .(set_id, source, tier, celltype, celltype_display, contrast, direction, headline, family, set_caution)]
setorder(FAM, set_id, best_p)
dump_csv(FAM, "motif_families")

SETS <- merge(MAN[, .(set_id, source, tier, celltype, contrast, direction, headline, n_fg_tested, n_bg,
                      match_status, set_caution)],
              R[, .(n_q_set = sum(q_set < Q_REPORT), n_q_tier = sum(q_tier < Q_REPORT), n_reported = sum(reported),
                    n_families = uniqueN(family[reported]), n_ctrl_hits = sum(in_ctrl),
                    n_both_directions = sum(both_directions_family),
                    top_families = if (any(reported)) {
                      f <- .SD[reported == TRUE, .(bp = min(p), n = .N), by = family][order(bp)]
                      paste(head(sprintf("%s (%d)", f$family, f$n), 5), collapse = ", ") } else ""),
                by = set_id], by = "set_id", sort = FALSE)
setorder(SETS, -headline, source, tier, set_id)
dump_csv(SETS, "motif_sets_summary")

# Recurrence: family x direction, across headline sets and across vendor sets.
REC <- FAM[, .(
  n_headline_sets = sum(headline),
  headline_sets = paste(celltype_display[headline], collapse = "; "),
  n_other_ours = sum(source == "ours" & !headline),
  n_vendor_sets = sum(source != "ours"),
  vendor_sets = paste(sprintf("%s:%s", base::sub("^vendor_", "", source[source != "ours"]), celltype_display[source != "ours"]), collapse = "; "),
  best_p_headline = if (any(headline)) min(best_p[headline]) else NA_real_,
  both_directions_anywhere = any(both_directions)), by = .(family, direction)]
setorder(REC, -n_headline_sets, best_p_headline, na.last = TRUE)
dump_csv(REC, "motif_family_recurrence")

# -----------------------------------------------------------------------------
# Cell 7: Phase 5, the trends, printed
# -----------------------------------------------------------------------------

hdr("Phase 5: trends")

say("  Reported motifs per set, as families with the number of motifs in brackets.")
say("  Headline sets first: our per-animal sets, without bulk and the blocked model.")
say("  'expr' = reported motifs whose TF is expressed / not expressed / unknown.")
say("")
show_set <- function(sid) {
  s <- SETS[set_id == sid]
  f <- FAM[set_id == sid]
  ex <- if (nrow(f)) sprintf("%d/%d/%d", sum(f$n_expressed), sum(f$n_not_expressed), sum(f$n_unknown)) else "-"
  say(sprintf("  %-34s %-5s fg %6s  reported %4d  expr %-10s %s", disp(s$celltype), s$direction, fmt_n(s$n_fg_tested),
              s$n_reported, ex, s$top_families))
}
subh("headline sets")
for (sid in SETS[headline == TRUE][order(tier, celltype, direction == "down"), set_id]) show_set(sid)
subh("our other sets (composition and the uncalibrated model)")
for (sid in SETS[source == "ours" & headline == FALSE, set_id]) show_set(sid)
for (src in setdiff(unique(SETS$source), "ours")) {
  subh(paste0(src, ": sets with at least one reported motif"))
  v <- SETS[source == src & n_reported > 0, set_id]
  if (!length(v)) say("  none") else for (sid in v) show_set(sid)
  say(sprintf("  (%d of %d %s sets have none)", sum(SETS$source == src & SETS$n_reported == 0), sum(SETS$source == src), src))
}

subh("families that recur")
say("  'headline' = how many of our headline sets report the family in that direction.")
say("  Agreement with the vendor's sets is not replication: same cells, same libraries.")
say(sprintf("  %-28s %-5s %8s %7s  %-9s %s", "family", "dir", "headline", "vendor", "best p", "headline sets"))
rr <- REC[n_headline_sets > 0]
for (i in seq_len(min(nrow(rr), 30L))) {
  say(sprintf("  %-28s %-5s %8d %7d  %-9s %s%s", substr(rr$family[i], 1, 28), rr$direction[i], rr$n_headline_sets[i],
              rr$n_vendor_sets[i], fmt_p(rr$best_p_headline[i]), rr$headline_sets[i],
              if (rr$both_directions_anywhere[i]) "   [both directions somewhere]" else ""))
}
if (!nrow(rr)) say("  none")

bd <- FAM[headline == TRUE & both_directions == TRUE, .(dirs = paste(sort(unique(direction)), collapse = "+")), by = .(celltype_display, family)]
if (nrow(bd)) {
  subh("reported in BOTH directions of one cell type (read as variable-peak signal)")
  for (i in seq_len(nrow(bd))) say(sprintf("  %-34s %s", bd$celltype_display[i], bd$family[i]))
} else ok("no family is reported in both directions of a headline cell type")

pc <- FAM[grepl(POSITIVE_CONTROL$set_pattern, set_id) & family == POSITIVE_CONTROL$family]
subh("positive control")
if (nrow(pc)) {
  ok(sprintf("%s in bulk down: %d motifs, best %s (%.2f fold, p %s). The method finds a known composition difference.",
             POSITIVE_CONTROL$family, pc$n_motifs[1], pc$best_motif[1], pc$best_enr_ratio[1], fmt_p(pc$best_p[1])))
} else wrn(sprintf("%s not reported in bulk down. If composition explains that set, the method missed it.", POSITIVE_CONTROL$family))

# -----------------------------------------------------------------------------
# Cell 8: Phase 6, the motifs ARC_16 scores per animal
# -----------------------------------------------------------------------------

hdr("Phase 6: motifs for the per-animal check (ARC_16)")

# One representative per family: the motif with the smallest p in any headline
# set. Each (cell type, direction) where the family is reported is a
# PRESPECIFIED test for ARC_16; everything else it computes is exploratory.
hf <- FAM[headline == TRUE]
fam_rank <- hf[, .(bp = min(best_p)), by = family][order(bp)]
fam_keep <- head(fam_rank$family, SCORE_MAX_FAMILIES)
rep_motif <- R[headline == TRUE & reported == TRUE & family %in% fam_keep][order(p), .SD[1], by = family][, .(family, motif_id, motif_name)]
SC <- merge(hf[family %in% fam_keep, .(family, set_id, celltype, contrast, direction, set_p = best_p,
                                        set_enr_ratio = best_enr_ratio, n_motifs, both_directions)],
            rep_motif, by = "family")
SC[, role := "reported"]
if (nrow(pc)) {
  SC <- rbind(SC, data.table(family = pc$family[1], set_id = pc$set_id[1], celltype = pc$celltype[1],
                             contrast = pc$contrast[1], direction = pc$direction[1], set_p = pc$best_p[1],
                             set_enr_ratio = pc$best_enr_ratio[1], n_motifs = pc$n_motifs[1],
                             both_directions = FALSE, motif_id = pc$best_motif_id[1], motif_name = pc$best_motif[1],
                             role = "positive_control"), use.names = TRUE)
}
setcolorder(SC, c("role", "family", "motif_id", "motif_name", "celltype", "contrast", "direction", "set_id"))
if (nrow(SC)) {
  dump_csv(SC, "score_motifs")
  say(sprintf("  %d families (of %d reported in headline sets), %d prespecified family x cell type x direction tests",
              uniqueN(SC[role == "reported", family]), nrow(fam_rank), nrow(SC[role == "reported"])))
  for (f in unique(SC$family)) say(sprintf("    %-22s %-22s %s", f, SC[family == f, motif_name][1],
        paste(sprintf("%s %s", disp(SC[family == f, celltype]), SC[family == f, direction]), collapse = "; ")))
} else wrn("nothing reported in a headline set, so there is nothing for ARC_16 to score")

# -----------------------------------------------------------------------------
# Cell 9: Phase 7, one figure of the trends
# -----------------------------------------------------------------------------

if (DO_FIG) tryCatch({
  hdr("Phase 7: figure")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is not installed")
  suppressPackageStartupMessages(library(ggplot2))
  fg <- FAM[headline == TRUE]
  if (!nrow(fg)) stop("nothing reported in a headline set")
  fam_order <- fg[, .(bp = min(best_p)), by = family][order(bp)]
  fam_show <- head(fam_order$family, FIG_MAX_FAMILIES)
  fg <- fg[family %in% fam_show]
  ct_order <- unique(c(disp("ALL_adjusted_2stage"), SETS[headline == TRUE][order(-n_fg_tested), disp(celltype)]))
  ct_order <- ct_order[ct_order %in% fg$celltype_display]
  fg[, x := factor(celltype_display, levels = ct_order)]
  fg[, y := factor(family, levels = rev(fam_show))]
  fg <- merge(fg, MAN[, .(set_id, higher_in)], by = "set_id", sort = FALSE)
  fg[, dir_lab := paste0(if (uniqueN(contrast) > 1L) paste0(contrast, ": ") else "", "more open in ",
                         ifelse(is.na(higher_in), direction, ifelse(higher_in %in% names(GROUP_LABELS), GROUP_LABELS[higher_in], higher_in))), by = set_id]
  fg[, dir_lab := factor(dir_lab, levels = unique(dir_lab[order(contrast, direction == "down")]))]
  fg[, size_v := pmin(30, -log10(pmax(best_q_tier, 1e-300)))]
  fg[, col_v := log2(pmax(best_enr_ratio, 1))]
  g <- ggplot(fg, aes(x = x, y = y)) +
    geom_point(aes(size = size_v, fill = col_v), shape = 21, colour = "#252525", stroke = 1) +
    facet_wrap(~ dir_lab, nrow = 1, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    scale_size_continuous(range = c(6, 22), name = "-log10 q\n(capped at 30)") +
    scale_fill_gradient(low = FIG_LOW, high = FIG_HIGH, name = "log2 fold\nenrichment",
                        guide = guide_colourbar(barheight = grid::unit(9, "cm"), barwidth = grid::unit(1.4, "cm"))) +
    labs(x = NULL, y = NULL,
         title = paste0("TF motif families enriched in differential ATAC peaks, ", TISSUE),
         subtitle = "Per-animal peak sets (p < 0.05). Discovery level: not yet tested per animal.") +
    theme_bw(base_size = FIG_TEXT) +
    theme(text = element_text(size = FIG_TEXT, colour = "#000000"),
          axis.text = element_text(size = FIG_TEXT, colour = "#000000"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          strip.text = element_text(size = FIG_TITLE), strip.background = element_rect(fill = "#F0F0F0"),
          plot.title = element_text(size = FIG_TITLE), plot.subtitle = element_text(size = FIG_TEXT),
          legend.title = element_text(size = FIG_TEXT), legend.text = element_text(size = FIG_TEXT),
          legend.spacing.y = grid::unit(1.5, "cm"), legend.key.height = grid::unit(2.2, "cm"),
          panel.grid.major = element_line(colour = FIG_GRID), panel.grid.minor = element_blank(),
          plot.margin = margin(20, 20, 20, 60))
  w <- max(30, 12 + 2 * 1.6 * length(ct_order)); h <- max(14, 9 + 0.95 * length(fam_show))
  for (ext in c("pdf", "png")) {
    f <- file.path(OUT_DIR, paste0("motif_trends_", TISSUE, ".", ext))
    ggsave(f, g, width = w, height = h, units = "in", dpi = FIG_DPI, limitsize = FALSE)
    say(paste0("    wrote ", f))
  }
}, error = function(e) wrn(paste0("figure not made: ", conditionMessage(e))))

hdr("Done")
say(sprintf("  %s reported motif x set rows in %s sets; %s in headline sets",
            fmt_n(nrow(REP)), fmt_n(uniqueN(REP$set_id)), fmt_n(sum(REP$headline))))
say(sprintf("  expression label: %s", if (EXPR_OK) "computed" else "NOT computed (all 'unknown')"))
say(sprintf("  elapsed: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
say(paste0("  output:  ", OUT_DIR))
say("")
say("  These are properties of the peak sets. Whether the animals of a group share them is")
say("  the next question: ARC_16 reads score_motifs and answers it with eight values per test.")
