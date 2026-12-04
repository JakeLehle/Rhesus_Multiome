#!/usr/bin/env Rscript
# =============================================================================
# ARC_10_recompute_da.R  <Brain|Colon>  [--layers=AB|A|B]  [--only=TOKEN,...]
#                                       [--no-tier1]
#
# Recomputes differential accessibility between conditions for every cell type
# in the rebuilt object, two ways, and writes one master table laid out like
# the vendor's peaks_da.csv.
#
#   Rscript /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_10_recompute_da.R Brain
#   Rscript .../ARC_10_recompute_da.R Brain --only=Microglia_1 --no-tier1   # quick check
#   Rscript .../ARC_10_recompute_da.R Brain --layers=B                      # pseudobulk only
#
# Normally submitted through ARC_10_submit.sh.
#
# -----------------------------------------------------------------------------
# THE TWO LAYERS
# -----------------------------------------------------------------------------
#
# LAYER A, cell level. Seurat FindMarkers on the ATAC assay, one cell type at a
#   time, treated arm against control. This is the vendor's method, run on our
#   object, and it exists to MEASURE DIVERGENCE from their table. It treats
#   cells as replicates when the experiment randomised animals, so it is
#   pseudoreplicated by design and never selects a peak for anything.
#
# LAYER B, per animal. Counts summed per animal within cell type, edgeR
#   quasi-likelihood, animals as the replicates. This is the statistic that is
#   allowed to select peaks for the motif analysis.
#
# -----------------------------------------------------------------------------
# WHAT ARC_09 MEASURED, AND HOW IT SET THE DEFAULTS BELOW (brain, 2026-11-14)
# -----------------------------------------------------------------------------
#
# Genohub supplied no methods, so these were read back from their own tables.
#
#   min.pct           0.25. The smallest max(pct_1, pct_2) in any vendor table
#                     is 0.2500 to 0.2510.
#   logfc.threshold   0.25. The smallest |avg_log2FC| is 0.2500 to 0.2501.
#   significance      NO filter. The largest p_val in their tables is 0.68. So
#                     a "vendor DA peak" is a peak that cleared min.pct and the
#                     fold-change floor, NOT a significant peak. Their tables
#                     are the tested set, and p_val_adj is where significance
#                     lives.
#   p_val_adj         Bonferroni over 204,136, which is every peak in their
#                     assay and not the number tested.
#   only.pos          FALSE.
#   ident.1           THCCBD in 12 of 12 brain tables, so a positive vendor
#                     atac_log2FC reads as higher in THC/CBD. Inferred from
#                     pct_1 and pct_2, with a median error of 0.026, which is
#                     larger than rounding, so indicative and not exact.
#   peak ids          the vendor's ids keep the 0-based BED start; ours are
#                     1-based (ARC_04 adds one). With that applied, 80.2% of
#                     their peaks have boundaries identical to ours and 99.94%
#                     overlap one of ours. So their set is largely the same
#                     merge, and a join on the raw id string silently matches
#                     1.5%. This script writes vendor_style_id on every row so
#                     the two tables can be joined directly.
#   test and data     NOT YET reproduced. The first preflight compared 24
#                     coincidental id matches instead of the real ones, so its
#                     "no candidate reproduces them" says nothing either way.
#                     ARC_09 now matches under the measured convention; if a
#                     rerun pins the test, change LAYER_A_TEST to match.
#   cell alignment    count columns and metadata rows are the same cells in the
#                     same order (they differed only in attributes).
#
# So Layer A uses min.pct 0.25 and logfc.threshold 0.25, which are measured,
# and the Wilcoxon test, which is Seurat's default and still an ASSUMPTION.
# min.pct 0.25 with logfc.threshold 0.25 is the pair in Seurat's own tutorial,
# where the test is left at its default. Until ARC_09 confirms the test, Layer A
# is an approximation of the vendor's method and must be described as one.
#
# presto is not installed in multiome_R, so FindMarkers uses its slower
# Wilcoxon. With min.pct at 0.25 only a few thousand peaks are tested per cell
# type, so that costs minutes, not hours.
#
# -----------------------------------------------------------------------------
# WHICH PEAKS GO FORWARD TO THE MOTIF ANALYSIS (revised 2026-11-15)
# -----------------------------------------------------------------------------
#
# The first full brain run showed that at the animal level no cell type has more
# small p-values than chance, so nothing survives FDR at 4 versus 4. Jake's
# decision is to go broad at the peak level and apply stringency at the motif
# level:
#
#     called_pb  =  pb_p_val < 0.05  and  |pb_logFC| > 0.25
#
# split by direction, from the per-animal layer only. The earlier rule asked for
# |log2FC| > 1, which kept 2.5 to 25% of the nominal peaks, mostly sparse ones,
# and excluded the NRP1 promoter at +0.955. The 0.25 floor matches the vendor's.
# Their 0.25 is on a cell-level Seurat fold change and this one is on a
# per-animal edgeR fold change, so the number matches and the scales do not
# exactly.
#
# These sets are NOT significant peaks. Within cell types the p < 0.05 rate sits
# at chance, so a set may be largely noise. pb_evidence on every row says how
# strong each peak is (fdr05, fdr10, p01, p05, ns), and da_recompute_groups
# carries the fraction at p < 0.05 beside the 5% expected, so the looseness of a
# set is always visible. ARC_13 judges every motif scan against matched
# non-significant peaks and a negative-control set for exactly this reason.
#
# To tighten later, change P_CALL (0.01 is the planned tighter pass) or
# LFC_CALL in Cell 1 and rerun; the cell-level layer is checkpointed.
#
# -----------------------------------------------------------------------------
# ACROSS ALL CELL TYPES: THREE MODELS, NOT EQUALLY TRUSTWORTHY
# -----------------------------------------------------------------------------
#
#   ALL_bulk             every cell summed per sample, edgeR, 4 versus 4. A
#                        valid animal-level test. Cell-type composition is part
#                        of what it sees. Brain: 8.8% at p < 0.05, 0 at FDR 0.05.
#   ALL_adjusted_2stage  ADDED 2026-11-15. Stage 1 fits each peak as
#                        sample + cell type and keeps one value per sample: its
#                        accessibility averaged over cell types with equal
#                        weight. Stage 2 tests those values between the groups.
#                        Composition-adjusted AND the replicates are the
#                        samples, so n is 8, not 86.
#   ALL_adjusted         ~ celltype + arm with the animal as a blocking factor.
#                        Brain: 990 peaks at FDR 0.05, but it estimated a
#                        within-animal correlation of 0.028 and so treated 86
#                        pseudobulks from 8 animals as nearly independent. Each
#                        animal is one library, and a library-level difference
#                        shows in every cell type from that animal. Kept for
#                        comparison and labelled UNCALIBRATED. Do not build a
#                        claim on it; use the two-stage model.
#
# -----------------------------------------------------------------------------
# ORIENTATION, FIXED
# -----------------------------------------------------------------------------
#
# Every log fold change in this script's output, both layers, is
#     group_1 minus group_2
# where group_1 is the treated or the later group. Positive means higher in
# group_1. The two group names are written on every row, so no sign is ever
# inferred from a contrast token. The token is kept identical to the vendor's
# only so the tables join.
#
# -----------------------------------------------------------------------------
# EVERYTHING IS INDEXED BY CELL NAME
# -----------------------------------------------------------------------------
#
# ARC_09 showed that colnames() of the ATAC count matrix is not identical() to
# the metadata rows, and then that the difference is attributes only: same
# cells, same order. Nothing here relies on that staying true. No count matrix
# is indexed by metadata position. The matrix is aligned to the metadata by name once, the alignment
# is asserted, and every group is then built from that one ordering.
#
# READS   02_arc/04_objects/<tissue>/seurat_<tissue>_rebuilt.rds
# WRITES  only into 02_arc/10_da/<tissue>/
#
# Jake Lehle, 2026-11
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(Signac)
  library(data.table)
})

# -----------------------------------------------------------------------------
# Cell 1: parameters
# -----------------------------------------------------------------------------

ANALYSIS_ROOT <- "/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome_ANALYSIS"
OBJ_ROOT      <- file.path(ANALYSIS_ROOT, "02_arc", "04_objects")
OUT_ROOT      <- file.path(ANALYSIS_ROOT, "02_arc", "10_da")

ANIMAL_ARM <- c("40872" = "THC/CBD", "40874" = "THC/CBD",
                "40877" = "THC/CBD", "40878" = "THC/CBD",
                "40873" = "VEH",     "40875" = "VEH",
                "40876" = "VEH",     "40879" = "VEH")

# Contrast tokens are the vendor's. group_1 is ALWAYS the treated or later
# group, whatever order the token names them in.
CONTRASTS <- list(
  Brain = c("THCCBD_vs_VEH"),
  Colon = c("VEH_vs_THCCBD", "VEH_vs_Pre", "THCCBD_vs_Pre")
)
CONTRAST_GROUPS <- list(           # c(group_1, group_2)
  THCCBD_vs_VEH = c("THCCBD", "VEH"),
  VEH_vs_THCCBD = c("THCCBD", "VEH"),
  VEH_vs_Pre    = c("VEH", "Pre"),
  THCCBD_vs_Pre = c("THCCBD", "Pre")
)

# --- Layer A, cell level -----------------------------------------------------
LAYER_A_TEST     <- "wilcox"   # ASSUMED, see the header
LAYER_A_MIN_PCT  <- 0.25       # measured from the vendor's tables
LAYER_A_LOGFC    <- 0.25       # measured from the vendor's tables
LAYER_A_MIN_CELLS <- 20        # cells per group before a cell-level test is run
LAYER_A_P_ADJ    <- 0.05       # called_cell: Bonferroni p_val_adj below this
# Same floor flags as MULTIOME_01, so the two tables can be filtered alike.
MIN_PCT_FLOOR            <- 0.02
MAX_PLAUSIBLE_ABS_LOG2FC <- 8.0

# --- Layer B, per animal -----------------------------------------------------
# Gate C, same values as ARC_06.
MIN_CELLS_PER_ANIMAL <- 10
MIN_ANIMALS_PER_ARM  <- 3

# --- which peaks go to the motif analysis (plan section 5, 2026-11-15) -------
# called_pb = pb_p_val < P_CALL and |pb_logFC| > LFC_CALL, by direction.
P_CALL         <- 0.05    # nominal. The planned tighter pass is 0.01.
LFC_CALL       <- 0.25    # was 1.0 until 2026-11-15; matches the vendor's floor
MIN_FOREGROUND <- 50      # regions per direction for a motif enrichment run
# Counted and reported for every group, never used to call:
P_TIGHT        <- 0.01
FDR_CALL       <- 0.05
FDR_SECONDARY  <- 0.10

# --- the condition effect across all cell types ------------------------------
TIER1_BULK     <- "ALL_bulk"              # every cell summed per sample
TIER1_2STAGE   <- "ALL_adjusted_2stage"   # per-sample cell-type-adjusted value, then group test
TIER1_ADJUSTED <- "ALL_adjusted"          # blocked model, UNCALIBRATED, comparison only
ALL_TOKENS     <- c(TIER1_BULK, TIER1_2STAGE, TIER1_ADJUSTED)

# The vendor's peak ids keep the 0-based BED start; ours are 1-based. Measured
# by ARC_09 on brain (vendor start + 1 = ours for 80.2% of their peaks). Run
# ARC_09 on Colon before trusting this value there.
VENDOR_START_SHIFT <- 1L

# Layer A is the slow part. Each cell type's result is kept on disk and reused.
USE_CHECKPOINTS <- TRUE

# Peaks whose genome-wide standing is printed at the end, because earlier
# claims rested on them.
SPOT_CHECK <- list(
  Brain = list(list(label = "NRP1 promoter", celltype = "Microglia_1",
                    peak = "chr9-33563188-33564105")),
  Colon = list()
)

# -----------------------------------------------------------------------------
# Cell 2: arguments and plumbing
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("usage: ARC_10_recompute_da.R <Brain|Colon> [--layers=AB|A|B] ",
       "[--only=TOKEN,...] [--no-tier1]")
}
TISSUE <- args[1]
if (!TISSUE %in% names(CONTRASTS)) stop("tissue must be Brain or Colon")

.rest <- args[-1]
.lay  <- grep("^--layers=", .rest, value = TRUE)
.only <- grep("^--only=", .rest, value = TRUE)
.unk  <- setdiff(.rest, c(.lay, .only, "--no-tier1"))
if (length(.unk)) stop("unrecognised argument(s): ", paste(.unk, collapse = ", "))

LAYERS <- if (length(.lay)) toupper(base::sub("^--layers=", "", .lay[1])) else "AB"
if (!LAYERS %in% c("AB", "A", "B")) stop("--layers must be AB, A or B")
DO_A <- grepl("A", LAYERS); DO_B <- grepl("B", LAYERS)
DO_TIER1 <- DO_B && !("--no-tier1" %in% .rest)
ONLY <- if (length(.only)) {
  g <- unlist(strsplit(base::sub("^--only=", "", .only[1]), "[,[:space:]]+"))
  g[nzchar(g)]
} else character(0)
SUBSET_RUN <- length(ONLY) > 0 || LAYERS != "AB" || !DO_TIER1

say  <- function(...) cat(paste0(..., "\n"))
hdr  <- function(x) { say(""); say(strrep("=", 76)); say(x); say(strrep("=", 76)) }
subh <- function(x) { say(""); say(paste0("--- ", x, " ---")) }
ok   <- function(x) say(paste0("  [ok]    ", x))
wrn  <- function(x) say(paste0("  [warn]  ", x))
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)

for (fn in c("say", "hdr", "subh", "ok", "wrn", "fmt_n", "dump_csv", "run_edger",
             "run_voom_block", "run_two_stage", "apply_calls", "assemble_group", "gate_of")) {
  if (exists(fn, envir = baseenv(), inherits = FALSE)) {
    stop("helper '", fn, "' collides with base::", fn, ". Rename it.")
  }
}

OUT_DIR  <- file.path(OUT_ROOT, TISSUE)
CKPT_DIR <- file.path(OUT_DIR, "layerA_checkpoints")
dir.create(CKPT_DIR, recursive = TRUE, showWarnings = FALSE)

# A subset run must never overwrite, or be mistaken for, the full table.
TAG <- if (SUBSET_RUN) "_SUBSET" else ""
dump_csv <- function(dt, stem) {
  p <- file.path(OUT_DIR, paste0(stem, "_", TISSUE, TAG, ".csv"))
  fwrite(dt, p)
  say(sprintf("    wrote %s  (%s rows)", p, fmt_n(nrow(dt))))
  invisible(p)
}

t_start <- Sys.time()
hdr(paste0("ARC_10_recompute_da : ", TISSUE))
say(paste0("host:      ", Sys.info()[["nodename"]]))
say(paste0("started:   ", format(t_start, "%Y-%m-%d %H:%M:%S")))
say(paste0("out:       ", OUT_DIR))
say(paste0("layers:    ", LAYERS, if (DO_TIER1) " + Tier 1" else ""))
say(paste0("contrasts: ", paste(CONTRASTS[[TISSUE]], collapse = ", ")))
if (SUBSET_RUN) {
  say("")
  say("  ***************************************************************")
  say("  *  SUBSET RUN. This is NOT the full recompute.                *")
  say("  ***************************************************************")
  if (length(ONLY)) say(paste0("  cell types: ", paste(ONLY, collapse = ", ")))
  say(paste0("  every output file carries ", TAG, " in its name"))
}
say("")
for (p in c("Seurat", "Signac", "Matrix", "data.table")) {
  say(sprintf("  %-12s %s", p, as.character(packageVersion(p))))
}
if (DO_B) {
  for (p in c("edgeR", "limma")) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop(p, " is not installed in this environment and Layer B needs it. ",
           "Install bioconductor-", tolower(p), ", or run with --layers=A.")
    }
    say(sprintf("  %-12s %s", p, as.character(packageVersion(p))))
  }
}
HAVE_PRESTO <- requireNamespace("presto", quietly = TRUE)
if (DO_A) say(sprintf("  %-12s %s", "presto",
                      if (HAVE_PRESTO) as.character(packageVersion("presto"))
                      else "not installed (Layer A still runs, more slowly)"))

# -----------------------------------------------------------------------------
# Cell 3: Phase 1, the object, aligned by cell name
# -----------------------------------------------------------------------------

hdr("Phase 1: object and groups")

rds <- file.path(OBJ_ROOT, TISSUE, paste0("seurat_", TISSUE, "_rebuilt.rds"))
if (!file.exists(rds)) stop("not found: ", rds)
say(paste0("  reading ", rds))
obj <- readRDS(rds)
DefaultAssay(obj) <- "ATAC"

md <- as.data.table(obj@meta.data, keep.rownames = "cell")
need_cols <- c("sample", "animal", "timepoint", "group", "celltype", "celltype_display")
miss_cols <- setdiff(need_cols, names(md))
if (length(miss_cols)) stop("metadata is missing: ", paste(miss_cols, collapse = ", "))
for (cl in need_cols) set(md, j = cl, value = as.character(md[[cl]]))

counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "CsparseMatrix")
cn_plain <- as.character(unname(colnames(counts)))
if (anyDuplicated(cn_plain)) stop("duplicated cell names in the ATAC count matrix")
if (identical(cn_plain, md$cell)) {
  ok("ATAC count columns and metadata rows are in the same order")
} else if (setequal(cn_plain, md$cell)) {
  wrn(sprintf("ATAC count columns are in a different order from the metadata (%s of %s moved); aligned by name",
              fmt_n(sum(cn_plain != md$cell)), fmt_n(nrow(md))))
  counts <- counts[, match(md$cell, cn_plain), drop = FALSE]
} else {
  both <- intersect(md$cell, cn_plain)
  wrn(sprintf("the ATAC assay and the metadata do not hold the same cells; continuing on the %s present in both",
              fmt_n(length(both))))
  md <- md[cell %in% both]
  counts <- counts[, match(md$cell, cn_plain), drop = FALSE]
}
colnames(counts) <- md$cell
if (!identical(colnames(counts), md$cell)) stop("count columns do not match the metadata after aligning by name")
peak_names <- rownames(counts)
ok(sprintf("%s cells, %s peaks", fmt_n(ncol(counts)), fmt_n(nrow(counts))))

# Arm from the animal, cross-checked against the loom for necropsy samples.
unknown_an <- setdiff(unique(md$animal), names(ANIMAL_ARM))
if (length(unknown_an)) stop("animal(s) not in ANIMAL_ARM: ", paste(unknown_an, collapse = ", "))
md[, arm_animal := unname(ANIMAL_ARM[animal])]
chk <- md[timepoint != "Pre", .(stim = paste(sort(unique(group)), collapse = "/")),
          by = .(animal, arm_animal)]
chk[, implied := fifelse(grepl("THC", stim), "THC/CBD",
                  fifelse(grepl("VEH", stim), "VEH", NA_character_))]
bad_arm <- chk[!is.na(implied) & implied != arm_animal]
if (nrow(bad_arm)) {
  stop("ANIMAL_ARM disagrees with the loom Stimulation for: ",
       paste(bad_arm$animal, collapse = ", "))
}
ok("ANIMAL_ARM agrees with the loom for every post-infection sample")

md[, cell_group := fifelse(timepoint == "Pre", "Pre",
                    fifelse(arm_animal == "THC/CBD", "THCCBD", "VEH"))]

ct_tab <- md[, .N, by = .(celltype, celltype_display)][order(-N)]
CELLTYPES <- ct_tab$celltype
if (length(ONLY)) {
  bad_only <- setdiff(ONLY, CELLTYPES)
  if (length(bad_only)) {
    stop("--only names cell type token(s) not in obj$celltype: ",
         paste(bad_only, collapse = ", "), "\n  tokens present: ",
         paste(CELLTYPES, collapse = ", "))
  }
  CELLTYPES <- intersect(CELLTYPES, ONLY)
}
LAB <- setNames(ct_tab$celltype_display, ct_tab$celltype)
say(sprintf("  cell types to run: %d of %d", length(CELLTYPES), nrow(ct_tab)))
print(md[, .N, by = .(timepoint, cell_group)][order(timepoint, cell_group)])

# Peak coordinates, parsed once.
pk_parts <- tstrsplit(peak_names, "-", fixed = TRUE)
PK <- data.table(peak_id = peak_names, chrom = pk_parts[[1]],
                 start = as.integer(pk_parts[[2]]), end = as.integer(pk_parts[[3]]))
PK[, width := end - start]          # same convention as MULTIOME_01
# The id this peak would carry in the vendor's tables, for a direct join.
PK[, vendor_style_id := paste0(chrom, "-", start - VENDOR_START_SHIFT, "-", end)]
rm(pk_parts)

# -----------------------------------------------------------------------------
# Cell 4: Phase 2, pseudobulk sums and detection fractions, in one pass each
#
# One sparse product gives peaks x (cell type, sample) counts for every unit at
# once, and a second on the binarised matrix gives peaks x (cell type, group)
# detection. Every later step slices these, so no cell is ever looked up by
# position again.
# -----------------------------------------------------------------------------

hdr("Phase 2: pseudobulk sums and detection fractions")

indicator <- function(key) {
  lv <- sort(unique(key[!is.na(key)]))
  i <- which(!is.na(key))
  Matrix::sparseMatrix(i = i, j = match(key[i], lv), x = 1,
                       dims = c(length(key), length(lv)),
                       dimnames = list(NULL, lv))
}

md[, unit := paste(celltype, sample, sep = "__")]          # cell type x sample
md[, grp_unit := paste(celltype, cell_group, sep = "__")]  # cell type x group
md[, all_grp := paste("ALL", cell_group, sep = "__")]

UNITS <- md[, .(n_cells = .N), by = .(unit, celltype, sample, animal, cell_group)]
SAMPLES <- md[, .(n_cells = .N), by = .(sample, animal, cell_group)]

t0 <- Sys.time()
PB  <- counts %*% indicator(md$unit)      # peaks x (celltype__sample)
PBS <- counts %*% indicator(md$sample)    # peaks x sample, all cells
rownames(PB) <- peak_names; rownames(PBS) <- peak_names
B <- counts; B@x <- as.numeric(B@x > 0)
DET  <- B %*% indicator(md$grp_unit)      # cells with the peak, per celltype__group
DETA <- B %*% indicator(md$all_grp)       # the same over all cells per group
rm(B); invisible(gc(FALSE))
N_GRP  <- md[, .N, by = grp_unit]; N_GRP  <- setNames(N_GRP$N,  N_GRP$grp_unit)
N_AGRP <- md[, .N, by = all_grp];  N_AGRP <- setNames(N_AGRP$N, N_AGRP$all_grp)
ok(sprintf("%d pseudobulk units, %d samples, %.1f min", ncol(PB), ncol(PBS),
           as.numeric(difftime(Sys.time(), t0, units = "mins"))))

pct_for <- function(key, idx) {
  # fraction of cells in group `key` carrying each peak in idx
  if (key %in% colnames(DET))  return(as.numeric(DET[idx, key]) / N_GRP[[key]])
  if (key %in% colnames(DETA)) return(as.numeric(DETA[idx, key]) / N_AGRP[[key]])
  rep(NA_real_, length(idx))
}

# Gate C for one cell type in one contrast.
gate_of <- function(ctk, gg) {
  u <- UNITS[celltype == ctk & cell_group %in% gg]
  u[, over := n_cells >= MIN_CELLS_PER_ANIMAL]
  u1 <- u[cell_group == gg[1]]; u2 <- u[cell_group == gg[2]]
  list(u1 = u1, u2 = u2,
       n_cells_1 = sum(u1$n_cells), n_cells_2 = sum(u2$n_cells),
       n_animals_1 = sum(u1$over), n_animals_2 = sum(u2$over),
       shared = length(intersect(u1$animal, u2$animal)),
       pass = sum(u1$over) >= MIN_ANIMALS_PER_ARM && sum(u2$over) >= MIN_ANIMALS_PER_ARM)
}

# -----------------------------------------------------------------------------
# Cell 5: the two models
# -----------------------------------------------------------------------------

# edgeR quasi-likelihood, group_1 against group_2, animals as replicates.
# Library size is each pseudobulk's total over ALL peaks, kept through the
# filter, so the normalisation is against the animal's whole accessible genome
# in that cell type and not against whichever peaks survive.
run_edger <- function(pb, grp_fac) {
  y <- edgeR::DGEList(counts = pb, group = grp_fac)
  keep <- edgeR::filterByExpr(y, group = grp_fac)
  if (sum(keep) < 10) return(NULL)
  y <- y[keep, , keep.lib.sizes = TRUE]
  y <- edgeR::calcNormFactors(y)
  des <- stats::model.matrix(~ grp_fac)
  y <- edgeR::estimateDisp(y, des)
  fit <- edgeR::glmQLFit(y, des, robust = TRUE)
  tt <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = 2), n = Inf, sort.by = "none")$table
  data.table(peak_id = rownames(tt), pb_logFC = tt$logFC, pb_logCPM = tt$logCPM,
             pb_F = tt$F, pb_p_val = tt$PValue, pb_fdr = tt$FDR)
}

# limma voom with the animal as a blocking factor, for Tier 1a, where one
# animal contributes a pseudobulk per cell type and those are not independent.
run_voom_block <- function(pb, des, block) {
  y <- edgeR::DGEList(counts = pb)
  keep <- edgeR::filterByExpr(y, design = des)
  if (sum(keep) < 10) return(NULL)
  y <- y[keep, , keep.lib.sizes = TRUE]
  y <- edgeR::calcNormFactors(y)
  v  <- limma::voom(y, des)
  dc <- limma::duplicateCorrelation(v, des, block = block)
  v  <- limma::voom(y, des, block = block, correlation = dc$consensus.correlation)
  dc <- limma::duplicateCorrelation(v, des, block = block)
  fit <- limma::lmFit(v, des, block = block, correlation = dc$consensus.correlation)
  fit <- limma::eBayes(fit, robust = TRUE)
  tt <- limma::topTable(fit, coef = ncol(des), number = Inf, sort.by = "none")
  list(tab = data.table(peak_id = rownames(tt), pb_logFC = tt$logFC,
                        pb_logCPM = tt$AveExpr, pb_F = tt$t^2,
                        pb_p_val = tt$P.Value, pb_fdr = tt$adj.P.Val),
       within_animal_cor = dc$consensus.correlation)
}

# Two-stage, composition-adjusted, with the SAMPLE as the replicate.
#
#   stage 1   per peak, voom-weighted fit of  logCPM ~ sample + cell type, with
#             the cell-type terms constrained to sum to zero. Each sample's
#             coefficient is then its accessibility at the average cell type,
#             every cell type weighted equally, whatever that sample's
#             composition was. A cell type missing from one sample is covered by
#             the model.
#   stage 2   those per-sample values, one column per sample, tested between
#             the two groups with limma. Residual degrees of freedom come from
#             the samples (6 for 4 versus 4), so a library-level difference
#             counts once per animal.
#
# filter_design is the design the blocked model filters on, so both models test
# the same peaks and their counts can be compared directly.
run_two_stage <- function(pb, samp, ctype, grp_of_sample, gg, filter_design) {
  samp_fac <- factor(samp)
  ct_fac   <- factor(ctype)
  des1 <- stats::model.matrix(~ 0 + samp_fac + ct_fac,
                              contrasts.arg = list(ct_fac = "contr.sum"))
  y <- edgeR::DGEList(counts = pb)
  keep <- edgeR::filterByExpr(y, design = filter_design)
  if (sum(keep) < 10) return(NULL)
  y <- y[keep, , keep.lib.sizes = TRUE]
  y <- edgeR::calcNormFactors(y)
  v <- limma::voom(y, des1)
  fit1 <- limma::lmFit(v, des1)
  ns <- nlevels(samp_fac)
  A <- fit1$coefficients[, seq_len(ns), drop = FALSE]
  colnames(A) <- levels(samp_fac)
  ok_row <- stats::complete.cases(A)
  A <- A[ok_row, , drop = FALSE]
  g2 <- factor(unname(grp_of_sample[levels(samp_fac)]), levels = c(gg[2], gg[1]))
  if (anyNA(g2)) stop("a sample has no group in the two-stage model")
  des2 <- stats::model.matrix(~ g2)
  fit2 <- limma::eBayes(limma::lmFit(A, des2), trend = TRUE, robust = TRUE)
  tt <- limma::topTable(fit2, coef = 2, number = Inf, sort.by = "none")
  list(tab = data.table(peak_id = rownames(tt), pb_logFC = tt$logFC,
                        pb_logCPM = tt$AveExpr, pb_F = tt$t^2,
                        pb_p_val = tt$P.Value, pb_fdr = tt$adj.P.Val),
       n_samples = ns, n_dropped = sum(!ok_row),
       df_residual = as.integer(stats::median(fit2$df.residual)),
       df_prior = stats::median(fit2$df.prior))
}

# Which peaks go to the motif analysis, and how strong each one is. Changes d
# by reference.
apply_calls <- function(d) {
  d[, pb_direction := fifelse(is.na(pb_logFC), NA_character_,
                       fifelse(pb_logFC > 0, "up", "down"))]
  d[, called_pb := !is.na(pb_p_val) & pb_p_val < P_CALL & abs(pb_logFC) > LFC_CALL]
  d[, pb_evidence := fifelse(is.na(pb_p_val), NA_character_,
                      fifelse(pb_fdr < FDR_CALL, "fdr05",
                       fifelse(pb_fdr < FDR_SECONDARY, "fdr10",
                        fifelse(pb_p_val < P_TIGHT, "p01",
                         fifelse(pb_p_val < P_CALL, "p05", "ns")))))]
  invisible(NULL)
}

# -----------------------------------------------------------------------------
# Cell 6: Phase 3, Layer A, cell level
# -----------------------------------------------------------------------------

LAYER_A <- list()
if (DO_A) {
  hdr("Phase 3: Layer A, cell-level FindMarkers")
  say(sprintf("  test.use = %s (assumed), min.pct = %.2f, logfc.threshold = %.2f (both measured)",
              LAYER_A_TEST, LAYER_A_MIN_PCT, LAYER_A_LOGFC))
  say("  Pseudoreplicated by design. Used to measure divergence from the vendor,")
  say("  never to select a peak.")

  t0 <- Sys.time()
  obj <- RunTFIDF(obj, assay = "ATAC", verbose = FALSE)
  ok(sprintf("TF-IDF computed, %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  # Identity by cell NAME. Cells outside md, if any, get their own class.
  id_vec <- setNames(rep("unassigned", ncol(obj)), colnames(obj))
  id_vec[md$cell] <- md$grp_unit
  obj$da_ident <- id_vec[colnames(obj)]
  Idents(obj) <- "da_ident"

  first_error_shown <- FALSE
  for (con in CONTRASTS[[TISSUE]]) {
    gg <- CONTRAST_GROUPS[[con]]
    subh(sprintf("%s   (%s minus %s)", con, gg[1], gg[2]))
    for (ctk in CELLTYPES) {
      key <- paste(con, ctk, sep = "|")
      id1 <- paste(ctk, gg[1], sep = "__"); id2 <- paste(ctk, gg[2], sep = "__")
      n1 <- if (id1 %in% names(N_GRP)) N_GRP[[id1]] else 0L
      n2 <- if (id2 %in% names(N_GRP)) N_GRP[[id2]] else 0L
      if (n1 < LAYER_A_MIN_CELLS || n2 < LAYER_A_MIN_CELLS) {
        say(sprintf("  %-26s skipped: %d and %d cells, under %d in a group",
                    ctk, n1, n2, LAYER_A_MIN_CELLS))
        next
      }
      ck <- file.path(CKPT_DIR, sprintf("A__%s__%s__%s_pct%.2f_lfc%.2f.rds", con, ctk,
                                        LAYER_A_TEST, LAYER_A_MIN_PCT, LAYER_A_LOGFC))
      if (USE_CHECKPOINTS && file.exists(ck)) {
        LAYER_A[[key]] <- readRDS(ck)
        say(sprintf("  %-26s from checkpoint, %s peaks", ctk, fmt_n(nrow(LAYER_A[[key]]))))
        next
      }
      t1 <- Sys.time()
      res <- tryCatch(
        FindMarkers(obj, ident.1 = id1, ident.2 = id2, assay = "ATAC",
                    test.use = LAYER_A_TEST, min.pct = LAYER_A_MIN_PCT,
                    logfc.threshold = LAYER_A_LOGFC, verbose = FALSE),
        error = function(e) {
          wrn(sprintf("%s: FindMarkers failed: %s", ctk, conditionMessage(e)))
          NULL
        })
      if (is.null(res)) {
        if (!first_error_shown) {
          say("          Layer B does not depend on this and still runs. If every cell")
          say("          type fails the same way, rerun with --layers=B and send me the")
          say("          message above.")
          first_error_shown <- TRUE
        }
        next
      }
      need <- c("p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")
      if (!all(need %in% names(res))) {
        wrn(sprintf("%s: FindMarkers returned columns %s; expected %s. Skipped.",
                    ctk, paste(names(res), collapse = ", "), paste(need, collapse = ", ")))
        next
      }
      a <- data.table(peak_id = rownames(res), atac_log2FC = res$avg_log2FC,
                      atac_p_val = res$p_val, atac_p_val_adj = res$p_val_adj,
                      fm_pct_1 = res$pct.1, fm_pct_2 = res$pct.2)
      saveRDS(a, ck)
      LAYER_A[[key]] <- a
      say(sprintf("  %-26s %5s vs %5s cells  %6s peaks tested  %5s at p_val_adj < %.2f  %.1f min",
                  ctk, fmt_n(n1), fmt_n(n2), fmt_n(nrow(a)),
                  fmt_n(sum(a$atac_p_val_adj < LAYER_A_P_ADJ, na.rm = TRUE)), LAYER_A_P_ADJ,
                  as.numeric(difftime(Sys.time(), t1, units = "mins"))))
    }
  }
  ok(sprintf("Layer A finished for %d group(s)", length(LAYER_A)))
}
rm(obj); invisible(gc(FALSE))

# -----------------------------------------------------------------------------
# Cell 7: Phase 4, Layer B, per-animal pseudobulk within cell type
# -----------------------------------------------------------------------------

LAYER_B <- list(); GATE <- list()
if (DO_B) hdr("Phase 4: Layer B, per-animal pseudobulk within cell type")

for (con in CONTRASTS[[TISSUE]]) {
  gg <- CONTRAST_GROUPS[[con]]
  if (DO_B) {
    subh(sprintf("%s   (%s minus %s; need %d cells per animal, %d animals per group)",
                 con, gg[1], gg[2], MIN_CELLS_PER_ANIMAL, MIN_ANIMALS_PER_ARM))
  }
  for (ctk in CELLTYPES) {
    key <- paste(con, ctk, sep = "|")
    g <- gate_of(ctk, gg)
    GATE[[key]] <- g
    if (!DO_B) next
    if (!g$pass) {
      say(sprintf("  %-26s Gate C FAIL: %d and %d animals over the floor  (%s | %s)", ctk,
                  g$n_animals_1, g$n_animals_2,
                  paste(sprintf("%s:%d", g$u1$sample, g$u1$n_cells), collapse = " "),
                  paste(sprintf("%s:%d", g$u2$sample, g$u2$n_cells), collapse = " ")))
      next
    }
    u <- rbind(g$u1[over == TRUE], g$u2[over == TRUE])
    pb <- as.matrix(PB[, u$unit, drop = FALSE])
    grp_fac <- factor(u$cell_group, levels = c(gg[2], gg[1]))   # coef 2 = group_1 - group_2
    res <- tryCatch(run_edger(pb, grp_fac), error = function(e) {
      wrn(sprintf("%s: edgeR failed: %s", ctk, conditionMessage(e))); NULL })
    if (is.null(res)) { say(sprintf("  %-26s no result", ctk)); next }
    LAYER_B[[key]] <- res
    say(sprintf("  %-26s %d vs %d animals  %7s peaks tested  FDR<0.05: %5s  p<0.05: %6s%s", ctk,
                g$n_animals_1, g$n_animals_2, fmt_n(nrow(res)),
                fmt_n(sum(res$pb_fdr < FDR_CALL)), fmt_n(sum(res$pb_p_val < P_CALL)),
                if (g$shared > 0) sprintf("  [%d animal(s) in both groups]", g$shared) else ""))
  }
}

# -----------------------------------------------------------------------------
# Cell 8: Phase 5, Tier 1, the condition effect across all cell types
#
# ALL_bulk: every cell summed per sample. What a bulk ATAC run would have seen,
#     cell-type composition included.
# ALL_adjusted_2stage: one cell-type-adjusted value per sample per peak, then a
#     test between groups with the samples as replicates. The composition-
#     adjusted model to rely on.
# ALL_adjusted: ~ celltype + arm with the animal as a blocking factor.
#     UNCALIBRATED (see the header); kept so the two can be compared.
# The two adjusted models use only cell types that cleared Gate C in this
# contrast, so no cell type enters with one arm, and they test the same peaks.
# -----------------------------------------------------------------------------

TIER1_NOTE <- list()
if (DO_TIER1) {
  hdr("Phase 5: Tier 1, across all cell types")
  if (length(ONLY)) wrn("--only is set, so Tier 1 covers ONLY those cell types, not the tissue")

  for (con in CONTRASTS[[TISSUE]]) {
    gg <- CONTRAST_GROUPS[[con]]
    subh(con)

    # --- 1b ---
    s <- SAMPLES[cell_group %in% gg]
    kb <- paste(con, TIER1_BULK, sep = "|")
    n1 <- sum(s$cell_group == gg[1]); n2 <- sum(s$cell_group == gg[2])
    GATE[[kb]] <- list(n_cells_1 = s[cell_group == gg[1], sum(n_cells)],
                       n_cells_2 = s[cell_group == gg[2], sum(n_cells)],
                       n_animals_1 = n1, n_animals_2 = n2,
                       shared = length(intersect(s[cell_group == gg[1], animal],
                                                 s[cell_group == gg[2], animal])),
                       pass = n1 >= MIN_ANIMALS_PER_ARM && n2 >= MIN_ANIMALS_PER_ARM)
    if (GATE[[kb]]$pass) {
      res <- tryCatch(run_edger(as.matrix(PBS[, s$sample, drop = FALSE]),
                                factor(s$cell_group, levels = c(gg[2], gg[1]))),
                      error = function(e) { wrn(paste0("1b failed: ", conditionMessage(e))); NULL })
      if (!is.null(res)) {
        LAYER_B[[kb]] <- res
        say(sprintf("  %-20s %d vs %d samples  %7s peaks tested  FDR<0.05: %5s  p<0.05: %6s (%.1f%%)",
                    TIER1_BULK, n1, n2, fmt_n(nrow(res)),
                    fmt_n(sum(res$pb_fdr < FDR_CALL)), fmt_n(sum(res$pb_p_val < P_CALL)),
                    100 * mean(res$pb_p_val < P_CALL)))
      }
    } else wrn(sprintf("%s: too few samples per group (%d and %d)", TIER1_BULK, n1, n2))

    # --- 1a ---
    ka <- paste(con, TIER1_ADJUSTED, sep = "|")
    ct_ok <- CELLTYPES[vapply(CELLTYPES, function(ctk) {
      k <- paste(con, ctk, sep = "|"); !is.null(GATE[[k]]) && isTRUE(GATE[[k]]$pass) }, logical(1))]
    u <- UNITS[celltype %in% ct_ok & cell_group %in% gg & n_cells >= MIN_CELLS_PER_ANIMAL]
    GATE[[ka]] <- list(n_cells_1 = u[cell_group == gg[1], sum(n_cells)],
                       n_cells_2 = u[cell_group == gg[2], sum(n_cells)],
                       n_animals_1 = uniqueN(u[cell_group == gg[1], animal]),
                       n_animals_2 = uniqueN(u[cell_group == gg[2], animal]),
                       shared = length(intersect(u[cell_group == gg[1], animal],
                                                 u[cell_group == gg[2], animal])),
                       pass = length(ct_ok) >= 2)
    if (length(ct_ok) < 2) {
      wrn(sprintf("%s: fewer than 2 cell types cleared Gate C, so there is nothing to adjust for",
                  TIER1_ADJUSTED))
    } else {
      t1 <- Sys.time()
      ct_fac  <- factor(u$celltype, levels = ct_ok)
      grp_fac <- factor(u$cell_group, levels = c(gg[2], gg[1]))
      des <- stats::model.matrix(~ ct_fac + grp_fac)       # last column is the arm
      pbm <- as.matrix(PB[, u$unit, drop = FALSE])

      # --- two-stage, the samples as replicates ---
      k2 <- paste(con, TIER1_2STAGE, sep = "|")
      s_grp <- unique(u[, .(sample, cell_group)])
      n1s <- sum(s_grp$cell_group == gg[1]); n2s <- sum(s_grp$cell_group == gg[2])
      GATE[[k2]] <- list(n_cells_1 = GATE[[ka]]$n_cells_1, n_cells_2 = GATE[[ka]]$n_cells_2,
                         n_animals_1 = n1s, n_animals_2 = n2s, shared = GATE[[ka]]$shared,
                         pass = n1s >= MIN_ANIMALS_PER_ARM && n2s >= MIN_ANIMALS_PER_ARM)
      if (GATE[[k2]]$pass) {
        t2 <- Sys.time()
        out2 <- tryCatch(run_two_stage(pbm, u$sample, ct_fac,
                                       setNames(s_grp$cell_group, s_grp$sample), gg, des),
                         error = function(e) { wrn(paste0("two-stage failed: ", conditionMessage(e))); NULL })
        if (!is.null(out2)) {
          LAYER_B[[k2]] <- out2$tab
          TIER1_NOTE[[k2]] <- sprintf("%d cell types, %d pseudobulks reduced to %d per-sample values; residual df %d, prior df %.1f",
                                      length(ct_ok), nrow(u), out2$n_samples,
                                      out2$df_residual, out2$df_prior)
          say(sprintf("  %-20s %d vs %d samples  %7s peaks tested  FDR<0.05: %5s  p<0.05: %6s (%.1f%%)  %.1f min",
                      TIER1_2STAGE, n1s, n2s, fmt_n(nrow(out2$tab)),
                      fmt_n(sum(out2$tab$pb_fdr < FDR_CALL)),
                      fmt_n(sum(out2$tab$pb_p_val < P_CALL)),
                      100 * mean(out2$tab$pb_p_val < P_CALL),
                      as.numeric(difftime(Sys.time(), t2, units = "mins"))))
          say(sprintf("  %-20s %s", "", TIER1_NOTE[[k2]]))
          if (out2$n_dropped) say(sprintf("  %-20s %s peak(s) dropped: a sample value could not be estimated",
                                          "", fmt_n(out2$n_dropped)))
        }
      } else wrn(sprintf("%s: too few samples per group (%d and %d)", TIER1_2STAGE, n1s, n2s))

      # --- blocked model, UNCALIBRATED, for comparison ---
      t1 <- Sys.time()
      out <- tryCatch(run_voom_block(pbm, des, u$animal),
                      error = function(e) { wrn(paste0("blocked model failed: ", conditionMessage(e))); NULL })
      if (!is.null(out)) {
        LAYER_B[[ka]] <- out$tab
        TIER1_NOTE[[ka]] <- sprintf("UNCALIBRATED: %d cell types, %d pseudobulks treated as near-independent, within-animal correlation %.3f",
                                    length(ct_ok), nrow(u), out$within_animal_cor)
        say(sprintf("  %-20s %7s peaks tested  FDR<0.05: %5s  p<0.05: %6s (%.1f%%)  %.1f min",
                    TIER1_ADJUSTED, fmt_n(nrow(out$tab)),
                    fmt_n(sum(out$tab$pb_fdr < FDR_CALL)),
                    fmt_n(sum(out$tab$pb_p_val < P_CALL)),
                    100 * mean(out$tab$pb_p_val < P_CALL),
                    as.numeric(difftime(Sys.time(), t1, units = "mins"))))
        say(sprintf("  %-20s %s", "", TIER1_NOTE[[ka]]))
      }
    }
  }
}

# -----------------------------------------------------------------------------
# Cell 9: Phase 6, assemble the master table
#
# One row per tissue / contrast / cell type / peak, for every peak that either
# layer tested. Leading columns are the vendor's peaks_da.csv layout, so an
# existing loader reads this file unchanged.
# -----------------------------------------------------------------------------

hdr("Phase 6: master table")

assemble_group <- function(con, ctk) {
  key <- paste(con, ctk, sep = "|")
  gg <- CONTRAST_GROUPS[[con]]
  a <- LAYER_A[[key]]; b <- LAYER_B[[key]]; g <- GATE[[key]]
  ids <- union(if (!is.null(a)) a$peak_id else character(0),
               if (!is.null(b)) b$peak_id else character(0))
  if (!length(ids)) return(NULL)
  idx <- match(ids, peak_names)
  d <- data.table(tissue = TISSUE, contrast = con, celltype = ctk,
                  peak_id = ids, chrom = PK$chrom[idx], start = PK$start[idx],
                  end = PK$end[idx], width = PK$width[idx])
  if (!is.null(a)) {
    d <- merge(d, a[, .(peak_id, atac_log2FC, atac_p_val, atac_p_val_adj)],
               by = "peak_id", all.x = TRUE, sort = FALSE)
  } else {
    d[, `:=`(atac_log2FC = NA_real_, atac_p_val = NA_real_, atac_p_val_adj = NA_real_)]
  }
  is_all <- ctk %in% ALL_TOKENS
  k1 <- paste(if (is_all) "ALL" else ctk, gg[1], sep = "__")
  k2 <- paste(if (is_all) "ALL" else ctk, gg[2], sep = "__")
  ix <- match(d$peak_id, peak_names)
  d[, pct_1 := round(pct_for(k1, ix), 3)]
  d[, pct_2 := round(pct_for(k2, ix), 3)]
  d[, min_pct := pmin(pct_1, pct_2)]
  d[, floor_flag := fcoalesce(min_pct < MIN_PCT_FLOOR, FALSE) |
                    fcoalesce(abs(atac_log2FC) > MAX_PLAUSIBLE_ABS_LOG2FC, FALSE)]
  d[, atac_direction_raw := fifelse(is.na(atac_log2FC), NA_character_,
                             fifelse(atac_log2FC > 0, "up_in_pct1", "down_in_pct1"))]
  d[, `:=`(group_1 = gg[1], group_2 = gg[2])]
  if (!is.null(b)) {
    d <- merge(d, b, by = "peak_id", all.x = TRUE, sort = FALSE)
  } else {
    d[, `:=`(pb_logFC = NA_real_, pb_logCPM = NA_real_, pb_F = NA_real_,
             pb_p_val = NA_real_, pb_fdr = NA_real_)]
  }
  d[, `:=`(n_animals_1 = g$n_animals_1, n_animals_2 = g$n_animals_2,
           n_cells_1 = g$n_cells_1, n_cells_2 = g$n_cells_2,
           gate_c_status = if (isTRUE(g$pass)) "pass" else "fail",
           pb_tested = !is.na(pb_p_val),
           called_cell = fcoalesce(atac_p_val_adj < LAYER_A_P_ADJ, FALSE))]
  apply_calls(d)
  d[, pb_model := if (ctk == TIER1_ADJUSTED) "UNCALIBRATED: limma voom, ~ celltype + arm, blocked on animal"
                  else if (ctk == TIER1_2STAGE) "two-stage: voom ~ sample + celltype, then limma on per-sample values"
                  else if (ctk == TIER1_BULK) "edgeR QL, all cells summed per sample"
                  else "edgeR QL, per-animal pseudobulk within cell type"]
  d[, celltype_display := if (is_all) ctk else unname(LAB[ctk])]
  d[, vendor_style_id := PK$vendor_style_id[match(peak_id, peak_names)]]

  summ <- data.table(
    tissue = TISSUE, contrast = con, celltype = ctk,
    celltype_display = if (is_all) ctk else unname(LAB[ctk]),
    group_1 = gg[1], group_2 = gg[2],
    n_cells_1 = g$n_cells_1, n_cells_2 = g$n_cells_2,
    n_animals_1 = g$n_animals_1, n_animals_2 = g$n_animals_2,
    animals_in_both_groups = g$shared,
    gate_c_status = if (isTRUE(g$pass)) "pass" else "fail",
    layerA_tested = if (is.null(a)) NA_integer_ else nrow(a),
    layerA_p_adj_05 = if (is.null(a)) NA_integer_ else sum(a$atac_p_val_adj < LAYER_A_P_ADJ, na.rm = TRUE),
    pb_tested = sum(d$pb_tested),
    pb_p05 = sum(d$pb_p_val < 0.05, na.rm = TRUE),
    # Against 5% expected by chance. The single most useful number per group.
    pb_pct_p05 = if (sum(d$pb_tested)) round(100 * sum(d$pb_p_val < 0.05, na.rm = TRUE) / sum(d$pb_tested), 2) else NA_real_,
    pb_p01 = sum(d$pb_p_val < P_TIGHT, na.rm = TRUE),
    pb_fdr10 = sum(d$pb_fdr < FDR_SECONDARY, na.rm = TRUE),
    pb_fdr05 = sum(d$pb_fdr < FDR_CALL, na.rm = TRUE),
    called_up = sum(d$called_pb & d$pb_direction == "up", na.rm = TRUE),
    called_down = sum(d$called_pb & d$pb_direction == "down", na.rm = TRUE),
    note = if (!is.null(TIER1_NOTE[[key]])) TIER1_NOTE[[key]] else "")
  summ[, `:=`(set_ok_up = called_up >= MIN_FOREGROUND, set_ok_down = called_down >= MIN_FOREGROUND)]
  setcolorder(d, c("tissue", "contrast", "celltype", "peak_id", "chrom", "start", "end",
                   "width", "atac_log2FC", "atac_p_val", "atac_p_val_adj", "pct_1", "pct_2",
                   "min_pct", "floor_flag", "atac_direction_raw", "group_1", "group_2",
                   "pb_logFC", "pb_logCPM", "pb_F", "pb_p_val", "pb_fdr",
                   "n_animals_1", "n_animals_2", "n_cells_1", "n_cells_2",
                   "gate_c_status", "pb_tested", "called_cell", "called_pb", "pb_direction",
                   "pb_evidence", "pb_model", "celltype_display",
                   "vendor_style_id"))
  list(table = d, summary = summ)
}

tabs <- list(); summs <- list()
all_tokens <- c(CELLTYPES, if (DO_TIER1) ALL_TOKENS)
for (con in CONTRASTS[[TISSUE]]) {
  for (ctk in all_tokens) {
    key <- paste(con, ctk, sep = "|")
    if (is.null(GATE[[key]])) next
    out <- tryCatch(assemble_group(con, ctk), error = function(e) {
      wrn(sprintf("%s / %s: could not assemble: %s", con, ctk, conditionMessage(e))); NULL })
    if (is.null(out)) {
      # Nothing tested in either layer. Still one summary row, so a cell type
      # that failed Gate C is a recorded fact rather than an absence.
      g <- GATE[[key]]; gg <- CONTRAST_GROUPS[[con]]
      summs[[key]] <- data.table(
        tissue = TISSUE, contrast = con, celltype = ctk,
        celltype_display = if (ctk %in% names(LAB)) unname(LAB[ctk]) else ctk,
        group_1 = gg[1], group_2 = gg[2],
        n_cells_1 = g$n_cells_1, n_cells_2 = g$n_cells_2,
        n_animals_1 = g$n_animals_1, n_animals_2 = g$n_animals_2,
        animals_in_both_groups = g$shared,
        gate_c_status = if (isTRUE(g$pass)) "pass" else "fail",
        note = "no peaks tested in either layer")
      next
    }
    tabs[[key]] <- out$table; summs[[key]] <- out$summary
  }
}

master  <- rbindlist(tabs, use.names = TRUE, fill = TRUE)
groups_tab <- rbindlist(summs, use.names = TRUE, fill = TRUE)
rm(tabs); invisible(gc(FALSE))

if (!nrow(master)) stop("no group produced a result; nothing to write")

dump_csv(master, "peaks_da_recomputed")
dump_csv(groups_tab, "da_recompute_groups")
dump_csv(master[called_pb == TRUE], "peaks_da_called")

subh("per group: how many peaks, and which go to the motif analysis")
say(sprintf("  set = pb_p_val < %s and |pb_logFC| > %s, by direction (up = higher in group_1).",
            P_CALL, LFC_CALL))
say("  pct_p05 is the share of tested peaks at p < 0.05; chance alone gives 5.")
say(sprintf("  A set needs %d regions for a motif enrichment run.", MIN_FOREGROUND))
show_tab <- groups_tab[, .(celltype, gate = gate_c_status, tested = pb_tested,
                           pct_p05 = pb_pct_p05, p01 = pb_p01, fdr10 = pb_fdr10,
                           fdr05 = pb_fdr05, set_up = called_up, set_down = called_down)]
print(show_tab, nrows = 200)
small <- groups_tab[!is.na(called_up) & gate_c_status == "pass" &
                    (called_up < MIN_FOREGROUND | called_down < MIN_FOREGROUND)]
if (nrow(small)) {
  wrn(sprintf("set(s) under %d regions, site maps only: %s", MIN_FOREGROUND,
              paste(sprintf("%s (up %d, down %d)", small$celltype, small$called_up,
                            small$called_down), collapse = "; ")))
}
if (DO_TIER1 && all(c(TIER1_2STAGE, TIER1_ADJUSTED) %in% groups_tab$celltype)) {
  subh("the two composition-adjusted models, on the same peaks")
  cmp <- groups_tab[celltype %in% c(TIER1_BULK, TIER1_2STAGE, TIER1_ADJUSTED),
                    .(contrast, model = celltype, tested = pb_tested, pct_p05 = pb_pct_p05,
                      fdr10 = pb_fdr10, fdr05 = pb_fdr05)]
  print(cmp)
  say("  If ALL_adjusted calls far more than ALL_adjusted_2stage, the difference is")
  say("  what treating 86 pseudobulks as independent adds. Rely on the two-stage model.")
}

# -----------------------------------------------------------------------------
# Cell 10: spot checks and manifest
# -----------------------------------------------------------------------------

if (length(SPOT_CHECK[[TISSUE]])) {
  hdr("Spot checks: where earlier claims stand genome-wide")
  for (sc in SPOT_CHECK[[TISSUE]]) {
    x <- master[celltype == sc$celltype & peak_id == sc$peak]
    if (!nrow(x)) {
      say(sprintf("  %s (%s in %s): not tested in this run", sc$label, sc$peak, sc$celltype))
      next
    }
    for (i in seq_len(nrow(x))) {
      r <- x[i]
      rk <- master[celltype == sc$celltype & contrast == r$contrast & pb_tested == TRUE,
                   sum(pb_p_val <= r$pb_p_val)]
      nt <- master[celltype == sc$celltype & contrast == r$contrast, sum(pb_tested)]
      say(sprintf("  %s, %s, %s, %s", sc$label, sc$peak, sc$celltype, r$contrast))
      say(sprintf("    per-animal: log2FC %+.3f (%s minus %s), p %.3g, FDR %.3g, rank %s of %s tested",
                  r$pb_logFC, r$group_1, r$group_2, r$pb_p_val, r$pb_fdr, fmt_n(rk), fmt_n(nt)))
      say(sprintf("    cell-level: log2FC %s, p_val_adj %s;  pct %.3f vs %.3f",
                  if (is.na(r$atac_log2FC)) "not tested" else sprintf("%+.3f", r$atac_log2FC),
                  if (is.na(r$atac_p_val_adj)) "n/a" else sprintf("%.3g", r$atac_p_val_adj),
                  r$pct_1, r$pct_2))
      say(sprintf("    in the motif set: %s (%s)", if (isTRUE(r$called_pb)) "YES" else "no",
                  if (is.na(r$pb_evidence)) "not tested" else r$pb_evidence))
      say("    This FDR is over every peak tested in the cell type, which is the")
      say("    denominator ARC_06 phase 4 did not have.")
    }
  }
}

writeLines(c(
  "ARC_10_recompute_da manifest",
  paste0("tissue:              ", TISSUE),
  paste0("written:             ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("subset run:          ", SUBSET_RUN, if (length(ONLY)) paste0(" (", paste(ONLY, collapse = ","), ")") else ""),
  paste0("layers:              ", LAYERS, if (DO_TIER1) " + Tier 1" else ""),
  paste0("contrasts:           ", paste(CONTRASTS[[TISSUE]], collapse = ", ")),
  "orientation:         every log2FC is group_1 minus group_2; group_1 is the treated or later group",
  paste0("peak ids:            1-based start (ours). vendor_style_id = start - ", VENDOR_START_SHIFT,
         ", the vendor's 0-based convention, for joining to peaks_da.csv"),
  paste0("Layer A:             FindMarkers, test.use ", LAYER_A_TEST, " (assumed), min.pct ",
         LAYER_A_MIN_PCT, ", logfc.threshold ", LAYER_A_LOGFC, " (both measured from the vendor's tables)"),
  "                     an APPROXIMATION of the vendor's method; pseudoreplicated; never selects peaks",
  paste0("Layer B:             edgeR QL on per-animal pseudobulk; Gate C ", MIN_CELLS_PER_ANIMAL,
         " cells per animal, ", MIN_ANIMALS_PER_ARM, " animals per group"),
  paste0("motif sets:          called_pb = pb_p_val < ", P_CALL, " and |pb_logFC| > ", LFC_CALL,
         ", by direction; minimum ", MIN_FOREGROUND, " regions"),
  "                     NOT significant peaks: nominal sets, to be judged at the motif level",
  "                     against matched non-significant peaks and a negative control (ARC_13)",
  "across cell types:   ALL_bulk (valid, composition included); ALL_adjusted_2stage (valid,",
  "                     composition-adjusted, samples as replicates); ALL_adjusted (UNCALIBRATED)",
  paste0("Seurat / Signac:     ", packageVersion("Seurat"), " / ", packageVersion("Signac")),
  paste0("rows in master:      ", nrow(master)),
  paste0("groups:              ", nrow(groups_tab))
), file.path(OUT_DIR, paste0("MANIFEST_", TISSUE, TAG, ".txt")))

hdr("Done")
say(sprintf("  %s rows across %d groups", fmt_n(nrow(master)), uniqueN(master[, .(contrast, celltype)])))
say(sprintf("  elapsed: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
say(sprintf("  output:  %s", OUT_DIR))
say("")
say("  Read da_recompute_groups first. It says, per cell type, how many peaks")
say("  were tested, how far the p < 0.05 share sits from 5%, and the set sizes.")
say("  peaks_da_called holds the motif sets (called_pb). They are nominal sets,")
say("  not significant peaks.")
say("  Layer A columns (atac_*) are for comparing against the vendor. Layer B")
say("  columns (pb_*) are the ones a claim can rest on.")
if (SUBSET_RUN) {
  say("")
  wrn("This was a SUBSET run. Rerun without --only, --layers or --no-tier1 for the full table.")
}
invisible(gc(FALSE))
