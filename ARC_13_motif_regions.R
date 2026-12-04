#!/usr/bin/env Rscript
# =============================================================================
# ARC_13_motif_regions.R  <Brain|Colon>  [--only=TOKEN,...]  [--no-vendor]
#                                        [--refresh-pileup]
#
# Turns the peak sets from ARC_10 and the vendor's tables into the sequence
# files the motif scans read: for every set a foreground, a matched background
# of non-significant peaks, and a negative control.
#
# The fragment pass (about 4 minutes on brain) is cached, so a rerun after a
# change to the matching takes a couple of minutes.
#
#   sbatch --job-name=arc13_brain --partition=normal --cpus-per-task=8 --mem=200G \
#          --time=06:00:00 \
#          --output=/master/jlehle/WORKING/LOGS/arc13_regions_Brain_%j.out \
#          --wrap="source /master/jlehle/anaconda3/bin/activate multiome_R && \
#                  Rscript /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_13_motif_regions.R Brain"
#
# READS   02_arc/04_objects/<tissue>/seurat_<tissue>_rebuilt.rds  (cells, counts)
#         the fragment files the object points at                 (insertion sites)
#         02_arc/10_da/<tissue>/peaks_da_recomputed_<tissue>.csv  (our sets)
#         02_arc/11_peak_annotation/<tissue>/peak_annotation_<tissue>.csv
#         01_tidy/peaks_da.csv                                    (vendor sets)
#         /master/jlehle/WORKING/REFS/Mmul8/genome.fa
# WRITES  only into 02_arc/13_motif_regions/<tissue>/
#           motif_sets_<tissue>.csv          one row per set, every statistic
#           motif_run_list_<tissue>.tsv      the same sets, the columns ARC_14 reads
#           motif_set_members_<tissue>.csv   every region of every set, with its role
#           promoter_share_<tissue>.csv      the library diagnostic (Phase 2b)
#           sets/<set_id>.{fg,bg,ctrl}.fa
#
# -----------------------------------------------------------------------------
# WHAT A SET IS
# -----------------------------------------------------------------------------
#
# FOREGROUND   the peaks being asked about.
#   ours            pb_p_val < 0.05 and |pb_logFC| > 0.25 from ARC_10
#                   (called_pb), up and down kept apart. Nominal sets, not
#                   significant peaks.
#   vendor_all      every row the vendor delivered for a cell type: cleared 25%
#                   detection and |avg_log2FC| >= 0.25. Not significance-
#                   filtered.
#   vendor_sig      the vendor's p_val_adj < 0.05 subset.
#   Vendor sets are cell-level results and are labelled so.
#
# BACKGROUND   peaks from the SAME cell type that are clearly not differential,
#   matched to the foreground on GC content, accessibility, and promoter or
#   distal class. Nominal sets are not random samples of peaks: they lean toward
#   particular accessibility levels, GC content and class, and a motif test
#   against an unmatched background reports that lean as enrichment.
#     ours     tested peaks with pb_p_val > 0.5
#     vendor   peaks open in at least 25% of the cell type's cells that are NOT
#              in the vendor's table. Their list is restricted to highly
#              accessible peaks, so the pool has to be too.
#
# HOW THE MATCHING WORKS   balance comes before size.
#   The foreground is cut into strata: GC (5 bins) x accessibility (4 bins) x
#   promoter or distal. ONE ratio is used for the whole set, the same in every
#   stratum: r background regions and 1 control region per foreground region.
#   A different ratio per stratum is what the first version did, and it gave
#   the big sets a background with a different mix from the foreground.
#     r is the largest of 5, 4, 3, 2, 1 at which FG_KEEP_TARGET (95%) of the
#     foreground still finds r + 1 pool regions in its own stratum.
#     Where a stratum is short, the foreground regions that cannot be matched
#     are LEFT OUT OF THE TEST (role fg_untested in the members table). They
#     are chosen at random within the stratum, so nothing is selected on, and
#     the foreground that is tested matches its background stratum for stratum.
#   match_status in the tables:
#     full        at least 95% of the foreground is tested
#     trimmed     50% to 95% is tested; the rest had no comparable background.
#                 The result describes the tested part only.
#     unmatched   under 50% could be matched. Not runnable.
#   The vendor's pool is left as defined above (decision of 2026-11-16), so a
#   vendor set whose foreground sits below the pool's 25% floor stays trimmed
#   or unmatched instead of having its pool widened.
#
# NEGATIVE CONTROL   a second matched set drawn from the same pool, disjoint
#   from the background, and written as if it were a foreground. ARC_14 runs it
#   through the identical test. These peaks are not expected to be under a
#   treatment-related factor, so a motif that comes up significant in the
#   control is a false positive of the method and is flagged wherever else it
#   appears.
#
# -----------------------------------------------------------------------------
# THE REGION THAT IS SCANNED
# -----------------------------------------------------------------------------
#
# Consensus peaks are 941 bp at the median and 3,004 at most, and carry no
# summit. Each peak is trimmed to the 200 bp window inside it holding the most
# Tn5 insertions (plan decision D6). Insertions are counted from the fragment
# files, both ends of every fragment, in 50 bp bins.
#
# The window is chosen PER CELL TYPE, from that cell type's own cells, because
# the open core of a shared peak need not sit in the same place in microglia and
# in oligodendrocytes. A cell type with too few insertions in a peak to place a
# window (under MIN_CUTS_CT) uses the window from all cells pooled, and
# region_source records which. Foreground, background and control go through
# the same step, so the trimming cannot favour one of them.
#
# The fragment pass is the slow part. Its result is cached and reused; pass
# --refresh-pileup to recompute.
#
# -----------------------------------------------------------------------------
# WHAT THIS SCRIPT DOES NOT DO
# -----------------------------------------------------------------------------
#
# Promoter or distal is taken from ARC_11 at the level of the whole peak. The
# plan said to refine it to the 200 bp region; that is deferred, since the class
# is used here only as a matching covariate.
#
# No motif is scanned here. ARC_14 does that, in the meme_suite environment.
#
# -----------------------------------------------------------------------------
# THE LIBRARY DIAGNOSTIC (Phase 2b)
# -----------------------------------------------------------------------------
#
# Promoter peaks are the high-signal end of an ATAC library. A library with
# better signal-to-noise puts a larger share of its in-peak counts in them, and
# after normalisation that reads as "promoter peaks up" in that library. The
# across-cell-types set leans promoter in one direction (16% promoter among the
# up peaks, 4% among the down), so Phase 2b prints the promoter share of
# in-peak counts for every library, overall and within each cell type, the two
# groups side by side. It decides nothing; it says whether the lean has a
# technical explanation available.
#
# Jake Lehle, 2026-11
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(data.table)
})

# -----------------------------------------------------------------------------
# Cell 1: parameters
# -----------------------------------------------------------------------------

ANALYSIS_ROOT <- "/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome_ANALYSIS"
OBJ_ROOT  <- file.path(ANALYSIS_ROOT, "02_arc", "04_objects")
DA_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "10_da")
ANN_ROOT  <- file.path(ANALYSIS_ROOT, "02_arc", "11_peak_annotation")
OUT_ROOT  <- file.path(ANALYSIS_ROOT, "02_arc", "13_motif_regions")
TIDY_DIR  <- file.path(ANALYSIS_ROOT, "01_tidy")
GENOME_FA <- "/master/jlehle/WORKING/REFS/Mmul8/genome.fa"

ANIMAL_ARM <- c("40872" = "THC/CBD", "40874" = "THC/CBD",
                "40877" = "THC/CBD", "40878" = "THC/CBD",
                "40873" = "VEH",     "40875" = "VEH",
                "40876" = "VEH",     "40879" = "VEH")

CONTRASTS <- list(Brain = c("THCCBD_vs_VEH"),
                  Colon = c("VEH_vs_THCCBD", "VEH_vs_Pre", "THCCBD_vs_Pre"))
# c(group_1, group_2); "up" always means higher in group_1, as in ARC_10.
CONTRAST_GROUPS <- list(THCCBD_vs_VEH = c("THCCBD", "VEH"),
                        VEH_vs_THCCBD = c("THCCBD", "VEH"),
                        VEH_vs_Pre    = c("VEH", "Pre"),
                        THCCBD_vs_Pre = c("THCCBD", "Pre"))

# Which group the vendor used as ident.1, per tissue and contrast. MEASURED by
# ARC_09, never assumed: brain is THCCBD in 12 of 12 tables. A contrast missing
# here gets no vendor sets, because the direction of their fold change would be
# a guess. Run ARC_09 on Colon and fill this in.
VENDOR_IDENT1 <- list(Brain = c(THCCBD_vs_VEH = "THCCBD"),
                      Colon = character(0))
VENDOR_START_SHIFT <- 1L     # vendor start + 1 = ours (ARC_09)
VENDOR_MIN_PCT     <- 0.25   # their min.pct, measured
VENDOR_P_ADJ       <- 0.05

# The region.
BIN         <- 50L           # bp per insertion bin
REGION_W    <- 200L          # bp scanned per peak (D6)
MIN_CUTS_CT <- 100L          # insertions a cell type needs in a peak to place its own window

# Background and control.
BG_MIN_P       <- 0.5        # our pool: tested and pb_p_val above this
BG_RATIO       <- 5L         # most background regions per foreground region; the set's ratio is the
                             # largest of BG_RATIO..1 that keeps FG_KEEP_TARGET of the foreground
FG_KEEP_TARGET <- 0.95       # share of the foreground a ratio must keep to be chosen ("full")
FG_KEEP_MIN    <- 0.50       # below this at 1 to 1 the set is "unmatched" and not runnable.
                             # Raise to 0.95 to run only sets that keep nearly all their foreground.
N_GC_BINS      <- 5L
N_ACC_BINS     <- 4L
MIN_FOREGROUND <- 50L        # tested foreground below this: written but not runnable. SEA's 10%
                             # hold-out needs 5 sequences, which is this number.
# A runnable set is flagged "not balanced" beyond these. Flag only; it still runs.
BAL_GC      <- 0.01          # |mean GC foreground - background|
BAL_PROM    <- 0.02          # |promoter share foreground - background|
BAL_ACC_SMD <- 0.25          # |mean accessibility difference| in foreground standard deviations

# Phase 2b: a cell type x library needs this many cells to be shown.
MIN_CELLS_DIAG <- 10L

ALL_TOKENS <- c("ALL_bulk", "ALL_adjusted_2stage", "ALL_adjusted")
SET_NOTES <- c(
  ALL_bulk = "composition included: differences in cell-type mix between animals enter this set, so expect cell-identity motifs",
  ALL_adjusted_2stage = "composition-adjusted, samples as replicates: the across-cell-types set to rely on",
  ALL_adjusted = "UNCALIBRATED model, comparison only")

# Genes whose window peaks are written whole, for site maps in ARC_14.
NAMED_GENES <- list(Brain = c("NRP1", "VSIG4", "FOLR2"), Colon = character(0))

SEED <- 20261116L

# -----------------------------------------------------------------------------
# Cell 2: arguments and plumbing
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("usage: ARC_13_motif_regions.R <Brain|Colon> [--only=TOKEN,...] [--no-vendor] [--refresh-pileup]")
}
TISSUE <- args[1]
if (!TISSUE %in% names(CONTRASTS)) stop("tissue must be Brain or Colon")
.rest <- args[-1]
.only <- grep("^--only=", .rest, value = TRUE)
.unk  <- setdiff(.rest, c(.only, "--no-vendor", "--refresh-pileup"))
if (length(.unk)) stop("unrecognised argument(s): ", paste(.unk, collapse = ", "))
ONLY <- if (length(.only)) {
  g <- unlist(strsplit(base::sub("^--only=", "", .only[1]), "[,[:space:]]+")); g[nzchar(g)]
} else character(0)
DO_VENDOR <- !("--no-vendor" %in% .rest)
REFRESH   <- "--refresh-pileup" %in% .rest
SUBSET_RUN <- length(ONLY) > 0 || !DO_VENDOR

say  <- function(...) cat(paste0(..., "\n"))
hdr  <- function(x) { say(""); say(strrep("=", 76)); say(x); say(strrep("=", 76)) }
subh <- function(x) { say(""); say(paste0("--- ", x, " ---")) }
ok   <- function(x) say(paste0("  [ok]    ", x))
wrn  <- function(x) say(paste0("  [warn]  ", x))
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)

for (fn in c("say", "hdr", "subh", "ok", "wrn", "fmt_n", "dump_csv", "indicator",
             "pile_one_library", "dense_bins", "best_window", "gc_for", "build_set", "seed_for")) {
  if (exists(fn, envir = baseenv(), inherits = FALSE)) {
    stop("helper '", fn, "' collides with base::", fn, ". Rename it.")
  }
}
for (p in c("Rsamtools", "Biostrings", "parallel")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("package ", p, " is not installed in this environment")
}

TAG <- if (SUBSET_RUN) "_SUBSET" else ""
OUT_DIR <- file.path(OUT_ROOT, TISSUE)
SET_DIR <- file.path(OUT_DIR, paste0("sets", TAG))
dir.create(SET_DIR, recursive = TRUE, showWarnings = FALSE)
dump_csv <- function(dt, stem) {
  p <- file.path(OUT_DIR, paste0(stem, "_", TISSUE, TAG, ".csv"))
  fwrite(dt, p)
  say(sprintf("    wrote %s  (%s rows)", p, fmt_n(nrow(dt))))
  invisible(p)
}

NCORE <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
if (is.na(NCORE) || NCORE < 1L) NCORE <- 1L

t_start <- Sys.time()
hdr(paste0("ARC_13_motif_regions : ", TISSUE))
say(paste0("host:     ", Sys.info()[["nodename"]], "   cores: ", NCORE))
say(paste0("started:  ", format(t_start, "%Y-%m-%d %H:%M:%S")))
say(paste0("out:      ", OUT_DIR))
say(sprintf("region:   %d bp at the insertion maximum, %d bp bins", REGION_W, BIN))
say(sprintf("matching: GC (%d bins) x accessibility (%d bins) x promoter/distal; one ratio per set, up to %d to 1",
            N_GC_BINS, N_ACC_BINS, BG_RATIO))
if (SUBSET_RUN) {
  say("")
  say("  *** SUBSET RUN: outputs carry _SUBSET and are not the full set of files ***")
  if (length(ONLY)) say(paste0("  cell types: ", paste(ONLY, collapse = ", ")))
  if (!DO_VENDOR) say("  vendor sets skipped")
}

# -----------------------------------------------------------------------------
# Cell 3: Phase 1, object, cells, peaks, fragment files
# -----------------------------------------------------------------------------

hdr("Phase 1: object, peaks and fragment files")

rds <- file.path(OBJ_ROOT, TISSUE, paste0("seurat_", TISSUE, "_rebuilt.rds"))
if (!file.exists(rds)) stop("not found: ", rds)
say(paste0("  reading ", rds))
obj <- readRDS(rds)

md <- as.data.table(obj@meta.data, keep.rownames = "cell")
for (cl in c("sample", "animal", "timepoint", "celltype")) {
  if (!cl %in% names(md)) stop("metadata is missing: ", cl)
  set(md, j = cl, value = as.character(md[[cl]]))
}
unknown_an <- setdiff(unique(md$animal), names(ANIMAL_ARM))
if (length(unknown_an)) stop("animal(s) not in ANIMAL_ARM: ", paste(unknown_an, collapse = ", "))
md[, cell_group := fifelse(timepoint == "Pre", "Pre",
                    fifelse(unname(ANIMAL_ARM[animal]) == "THC/CBD", "THCCBD", "VEH"))]

counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "CsparseMatrix")
cn_plain <- as.character(unname(colnames(counts)))
if (!setequal(cn_plain, md$cell)) {
  both <- intersect(md$cell, cn_plain)
  wrn(sprintf("ATAC assay and metadata hold different cells; continuing on the %s in both", fmt_n(length(both))))
  md <- md[cell %in% both]
}
counts <- counts[, match(md$cell, cn_plain), drop = FALSE]
colnames(counts) <- md$cell
peak_names <- rownames(counts)
NPK <- length(peak_names)

pp <- tstrsplit(peak_names, "-", fixed = TRUE)
PK <- data.table(pk = seq_len(NPK), peak_id = peak_names, chrom = pp[[1]],
                 start = as.integer(pp[[2]]), end = as.integer(pp[[3]]))
rm(pp)
PK[, width := end - start + 1L]
ok(sprintf("%s cells, %s peaks; peak width median %s, max %s", fmt_n(nrow(md)), fmt_n(NPK),
           fmt_n(stats::median(PK$width)), fmt_n(max(PK$width))))

# Promoter or distal, from ARC_11. Read here because Phase 2b needs it while the
# counts are still in memory.
ann_path <- file.path(ANN_ROOT, TISSUE, paste0("peak_annotation_", TISSUE, ".csv"))
if (!file.exists(ann_path)) stop("not found: ", ann_path, "\n  run ARC_11 on ", TISSUE, " first")
ANN <- fread(ann_path, select = c("peak_id", "region_class", "promoter_genes", "nearest_tss_gene"))
CLASS <- ANN$region_class[match(peak_names, ANN$peak_id)]
if (anyNA(CLASS)) stop(sum(is.na(CLASS)), " peaks have no class in the annotation; rerun ARC_11")
ok(sprintf("class from ARC_11: %s promoter, %s distal", fmt_n(sum(CLASS == "promoter")),
           fmt_n(sum(CLASS == "distal"))))

CT_LEVELS <- sort(unique(md$celltype))
K <- length(CT_LEVELS)
ALLCOL <- K + 1L                       # column for "all cells pooled"
COLNAMES <- c(CT_LEVELS, "ALL")
ct_index <- setNames(seq_len(K), CT_LEVELS)
cell_ct  <- setNames(unname(ct_index[md$celltype]), md$cell)

# Fragment files and, for each, the map from barcode-in-file to cell type.
frag_list <- Fragments(obj[["ATAC"]])
if (!length(frag_list)) stop("the object carries no fragment files")
LIBS <- lapply(frag_list, function(f) {
  path <- GetFragmentData(f, "path")
  cm <- tryCatch(GetFragmentData(f, "cells"), error = function(e) NULL)
  if (is.null(cm) || !length(cm)) stop("fragment object has no cell map: ", path)
  # Signac's convention: names are the cell names in the object, values are the
  # barcodes as written in the file. Checked, because a reversed map would
  # silently match nothing.
  obj_names <- names(cm); file_bc <- unname(cm)
  if (is.null(obj_names) || !any(obj_names %in% md$cell)) {
    if (any(file_bc %in% md$cell)) { tmp <- obj_names; obj_names <- file_bc; file_bc <- tmp }
    else stop("the cell map of ", path, " matches no cell in the object")
  }
  keep <- obj_names %in% md$cell & !is.na(file_bc)
  list(path = path, bc2ct = setNames(unname(cell_ct[obj_names[keep]]), file_bc[keep]))
})
for (L in LIBS) {
  if (!file.exists(L$path)) stop("fragment file not found: ", L$path)
  say(sprintf("  %-12s %6s cells  %s", basename(dirname(dirname(L$path))),
              fmt_n(length(L$bc2ct)), L$path))
}
n_mapped <- sum(vapply(LIBS, function(L) length(L$bc2ct), integer(1)))
if (n_mapped != nrow(md)) {
  wrn(sprintf("%s cells are mapped to a fragment file, the object has %s", fmt_n(n_mapped), fmt_n(nrow(md))))
} else ok(sprintf("every one of %s cells is mapped to a fragment file", fmt_n(n_mapped)))
rm(obj); invisible(gc(FALSE))

# -----------------------------------------------------------------------------
# Cell 4: Phase 2, detection fractions (for the vendor pools)
# -----------------------------------------------------------------------------

hdr("Phase 2: detection fraction of every peak in every cell type")

indicator <- function(key) {
  lv <- sort(unique(key[!is.na(key)]))
  i <- which(!is.na(key))
  Matrix::sparseMatrix(i = i, j = match(key[i], lv), x = 1,
                       dims = c(length(key), length(lv)), dimnames = list(NULL, lv))
}
# Per-cell totals for Phase 2b, taken while the counts are still in memory.
cell_tot  <- as.numeric(Matrix::colSums(counts))
cell_prom <- as.numeric(Matrix::crossprod(counts, as.numeric(CLASS == "promoter")))
B <- counts; B@x <- as.numeric(B@x > 0)
rm(counts); invisible(gc(FALSE))
md[, grp_unit := paste(celltype, cell_group, sep = "__")]
DETG <- as.matrix(B %*% indicator(md$grp_unit))          # peaks x (celltype__group), counts of cells
n_grp <- md[, .N, by = grp_unit]; n_grp <- setNames(n_grp$N, n_grp$grp_unit)
DETG <- sweep(DETG, 2, n_grp[colnames(DETG)], "/")
ALLDET <- as.numeric(Matrix::rowSums(B)) / ncol(B)      # fraction of ALL cells with the peak
rm(B); invisible(gc(FALSE))
ok(sprintf("%d cell type x group columns", ncol(DETG)))

# max over the two groups of a contrast: the quantity the vendor's min.pct tests
pct_max_for <- function(ctk, gg) {
  cols <- intersect(paste(ctk, gg, sep = "__"), colnames(DETG))
  if (!length(cols)) return(rep(NA_real_, NPK))
  if (length(cols) == 1L) return(DETG[, cols])
  pmax(DETG[, cols[1]], DETG[, cols[2]])
}

# -----------------------------------------------------------------------------
# Cell 4b: Phase 2b, promoter share of in-peak counts per library
# -----------------------------------------------------------------------------

hdr("Phase 2b: promoter share of in-peak counts, per library")

PS <- data.table(celltype = md$celltype, sample = md$sample, animal = md$animal,
                 group = md$cell_group, tot = cell_tot, prom = cell_prom)
rm(cell_tot, cell_prom)
PSH <- rbind(
  PS[, .(celltype = "ALL", n_cells = .N, counts_in_peaks = sum(tot), counts_in_promoter_peaks = sum(prom)),
     by = .(sample, animal, group)],
  PS[, .(n_cells = .N, counts_in_peaks = sum(tot), counts_in_promoter_peaks = sum(prom)),
     by = .(celltype, sample, animal, group)],
  use.names = TRUE)
PSH[, promoter_share := counts_in_promoter_peaks / pmax(1, counts_in_peaks)]
setcolorder(PSH, c("celltype", "sample", "animal", "group"))
rm(PS)
dump_csv(PSH, "promoter_share")

say(sprintf("  promoter peaks are %.1f%% of all peaks. Each number below is the share of a library's",
            100 * mean(CLASS == "promoter")))
say("  in-peak counts that fall in them. A cell type x library under ", MIN_CELLS_DIAG, " cells is shown as '-'.")
say("  p is a Welch t test on the libraries, descriptive only: 4 against 4 cannot carry more.")
ct_by_size <- md[, .N, by = celltype][order(-N), celltype]
short_sample <- function(x) base::sub(paste0("^", TISSUE, "_"), "", x)
for (con in CONTRASTS[[TISSUE]]) {
  gg <- CONTRAST_GROUPS[[con]]
  s1 <- sort(unique(PSH[group == gg[1], sample])); s2 <- sort(unique(PSH[group == gg[2], sample]))
  if (!length(s1) || !length(s2)) next
  subh(sprintf("%s: %s libraries first, then %s", con, gg[1], gg[2]))
  say(sprintf("  %-26s %s | %s | %7s %7s %7s %7s", "",
              paste(sprintf("%6s", short_sample(s1)), collapse = " "),
              paste(sprintf("%6s", short_sample(s2)), collapse = " "),
              gg[1], gg[2], "diff", "p"))
  n_higher <- 0L; n_lower <- 0L; n_rows <- 0L
  for (ctk in c("ALL", ct_by_size)) {
    d <- PSH[celltype == ctk & n_cells >= MIN_CELLS_DIAG]
    v1 <- d$promoter_share[match(s1, d$sample)]; v2 <- d$promoter_share[match(s2, d$sample)]
    cellf <- function(v) paste(ifelse(is.na(v), sprintf("%6s", "-"), sprintf("%6.3f", v)), collapse = " ")
    if (sum(!is.na(v1)) >= 3L && sum(!is.na(v2)) >= 3L) {
      m1 <- mean(v1, na.rm = TRUE); m2 <- mean(v2, na.rm = TRUE)
      pv <- tryCatch(stats::t.test(v1, v2)$p.value, error = function(e) NA_real_)
      say(sprintf("  %-26s %s | %s | %7.3f %7.3f %+7.3f %7.3f", ctk, cellf(v1), cellf(v2), m1, m2, m1 - m2, pv))
      if (ctk != "ALL") { n_rows <- n_rows + 1L; if (m1 > m2) n_higher <- n_higher + 1L else n_lower <- n_lower + 1L }
    } else {
      say(sprintf("  %-26s %s | %s | %s", ctk, cellf(v1), cellf(v2), "too few libraries with enough cells"))
    }
  }
  say(sprintf("  cell types where the %s libraries have the higher mean share: %d of %d", gg[1], n_higher, n_rows))
  say("  How to read it: if one group sits higher in most cell types and the libraries separate,")
  say("  a peak set that leans promoter in that direction has a library-quality explanation")
  say("  available, and the matched background (same promoter share) is what guards the motif test.")
  say("  If the groups overlap and the sign changes from cell type to cell type, it does not.")
}

# -----------------------------------------------------------------------------
# Cell 5: Phase 3, insertion pileup and the 200 bp window per peak
# -----------------------------------------------------------------------------

hdr("Phase 3: Tn5 insertions per peak, and the window with the most")

NB <- as.integer((max(PK$width) - 1L) %/% BIN + 1L)     # bins spanned by the widest peak
WB <- as.integer(REGION_W %/% BIN)                      # bins per window
cache <- file.path(OUT_DIR, sprintf("pileup_cache_%s_bin%d_w%d_min%d.rds", TISSUE, BIN, REGION_W, MIN_CUTS_CT))

# One library: stream the fragment file, keep fragments of annotated cells,
# count both insertion sites of each into (cell type, peak, bin).
PKL <- lapply(split(PK, by = "chrom"), function(d) { setorder(d, start); list(start = d$start, end = d$end, pk = d$pk) })
pile_one_library <- function(L) {
  data.table::setDTthreads(1L)
  bcfile <- tempfile(fileext = ".txt"); on.exit(unlink(bcfile), add = TRUE)
  writeLines(names(L$bc2ct), bcfile)
  # awk reads the barcode list first, then passes only fragment lines whose 4th
  # field is one of them. Header lines (#) fail the test and are dropped.
  cmd <- sprintf("zcat %s | awk -F'\\t' 'NR==FNR{a[$1];next} ($4 in a)' %s -",
                 shQuote(L$path), shQuote(bcfile))
  empty <- data.table(ct = integer(0), pk = integer(0), bin = integer(0), N = integer(0))
  fr <- tryCatch(fread(cmd = cmd, header = FALSE, sep = "\t", select = 1:4,
                       col.names = c("chrom", "start", "end", "bc"), showProgress = FALSE),
                 error = function(e) NULL)
  if (is.null(fr) || !nrow(fr)) return(list(tab = empty, n_fragments = 0L))
  fr[, ct := unname(L$bc2ct[bc])]
  out <- list()
  for (ch in intersect(names(PKL), unique(fr$chrom))) {
    x <- fr[chrom == ch]
    pkc <- PKL[[ch]]
    # fragment files are BED: start is 0-based, end is exclusive. The two
    # insertion sites in 1-based coordinates are start + 1 and end.
    cuts <- c(x$start + 1L, x$end); cts <- c(x$ct, x$ct)
    i <- findInterval(cuts, pkc$start)
    hit <- i > 0L
    hit[hit] <- cuts[hit] <= pkc$end[i[hit]]
    if (!any(hit)) next
    i <- i[hit]
    out[[ch]] <- data.table(ct = cts[hit], pk = pkc$pk[i],
                            bin = as.integer((cuts[hit] - pkc$start[i]) %/% BIN))[, .N, by = .(ct, pk, bin)]
  }
  list(tab = if (length(out)) rbindlist(out) else empty, n_fragments = nrow(fr))
}

dense_bins <- function(dt) {
  M <- matrix(0L, nrow = NPK, ncol = NB)
  if (nrow(dt)) M[cbind(dt$pk, dt$bin + 1L)] <- as.integer(dt$N)
  M
}
nb_peak <- as.integer((PK$width - 1L) %/% BIN + 1L)
# The WB-bin window with the most insertions, kept inside the peak, ties going
# to the window nearest the peak centre.
best_window <- function(M) {
  nw <- NB - WB + 1L
  W <- M[, 1:nw, drop = FALSE]
  if (WB > 1L) for (j in 2:WB) W <- W + M[, j:(j + nw - 1L), drop = FALSE]
  wstart <- col(W) - 1L
  last_ok <- pmax(nb_peak - WB, 0L)
  W[wstart > last_ok[row(W)]] <- -1L
  off <- abs((wstart + WB / 2) - (nb_peak / 2)[row(W)])
  best <- max.col(W - off * 1e-6, ties.method = "first")
  list(start_bin = as.integer(best - 1L), total = as.integer(rowSums(M)))
}

use_cache <- FALSE
if (file.exists(cache) && !REFRESH) {
  cc <- readRDS(cache)
  if (identical(cc$peak_names, peak_names) && identical(cc$colnames, COLNAMES)) {
    REGSTART <- cc$REGSTART; OWN <- cc$OWN; TOTAL <- cc$TOTAL
    use_cache <- TRUE
    ok(paste0("window positions read from cache: ", cache))
  } else wrn("cache does not match this object's peaks or cell types; recomputing")
  rm(cc)
}
if (!use_cache) {
  t0 <- Sys.time()
  say(sprintf("  reading %d fragment files on %d core(s)", length(LIBS), min(NCORE, length(LIBS))))
  res <- parallel::mclapply(LIBS, pile_one_library, mc.cores = min(NCORE, length(LIBS)),
                            mc.preschedule = FALSE)
  bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r), logical(1))
  if (any(bad)) {
    for (k in which(bad)) wrn(sprintf("fragment pass failed for %s: %s", LIBS[[k]]$path,
                                      if (is.null(res[[k]])) "no result (out of memory?)" else as.character(res[[k]])))
    stop("the fragment pass failed for ", sum(bad), " librar(ies)")
  }
  for (k in seq_along(res)) {
    say(sprintf("    %-12s %12s fragments from annotated cells, %12s insertions in peaks",
                basename(dirname(dirname(LIBS[[k]]$path))), fmt_n(res[[k]]$n_fragments),
                fmt_n(sum(res[[k]]$tab$N))))
    if (res[[k]]$n_fragments == 0L) {
      stop("no fragment of an annotated cell was read from ", LIBS[[k]]$path,
           ". The barcodes in the object's cell map do not match the file.")
    }
  }
  P <- rbindlist(lapply(res, function(r) r$tab))[, .(N = sum(N)), by = .(ct, pk, bin)]
  rm(res); invisible(gc(FALSE))
  ok(sprintf("pileup: %s (cell type, peak, bin) cells, %s insertions, %.1f min",
             fmt_n(nrow(P)), fmt_n(sum(P$N)), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  REGSTART <- matrix(0L, nrow = NPK, ncol = K + 1L, dimnames = list(NULL, COLNAMES))
  OWN      <- matrix(FALSE, nrow = NPK, ncol = K + 1L, dimnames = list(NULL, COLNAMES))
  TOTAL    <- matrix(0L, nrow = NPK, ncol = K + 1L, dimnames = list(NULL, COLNAMES))
  bw_all <- best_window(dense_bins(P[, .(N = sum(N)), by = .(pk, bin)]))
  REGSTART[, ALLCOL] <- bw_all$start_bin; OWN[, ALLCOL] <- TRUE; TOTAL[, ALLCOL] <- bw_all$total
  for (k in seq_len(K)) {
    bw <- best_window(dense_bins(P[ct == k]))
    own <- bw$total >= MIN_CUTS_CT
    REGSTART[, k] <- ifelse(own, bw$start_bin, bw_all$start_bin)
    OWN[, k] <- own; TOTAL[, k] <- bw$total
  }
  rm(P); invisible(gc(FALSE))
  saveRDS(list(peak_names = peak_names, colnames = COLNAMES, REGSTART = REGSTART,
               OWN = OWN, TOTAL = TOTAL), cache)
  ok(paste0("window positions cached: ", cache))
}

subh("how often a cell type placed its own window")
say(sprintf("  (needs %d insertions in the peak from that cell type; otherwise the pooled window is used)", MIN_CUTS_CT))
for (k in seq_len(K)) {
  say(sprintf("  %-26s own window for %7s peaks (%.1f%%);  median insertions per peak %s",
              CT_LEVELS[k], fmt_n(sum(OWN[, k])), 100 * mean(OWN[, k]),
              fmt_n(stats::median(TOTAL[, k]))))
}
say(sprintf("  %-26s median insertions per peak %s; peaks with none: %s", "all cells pooled",
            fmt_n(stats::median(TOTAL[, ALLCOL])), fmt_n(sum(TOTAL[, ALLCOL] == 0))))
agree <- vapply(seq_len(K), function(k) mean(REGSTART[OWN[, k], k] == REGSTART[OWN[, k], ALLCOL]), numeric(1))
say(sprintf("  own window identical to the pooled window: %.0f%% to %.0f%% of peaks across cell types",
            100 * min(agree, na.rm = TRUE), 100 * max(agree, na.rm = TRUE)))

# -----------------------------------------------------------------------------
# Cell 6: Phase 4, sequences and GC for every region in play
# -----------------------------------------------------------------------------

hdr("Phase 4: region sequences and GC content")

fai <- fread(paste0(GENOME_FA, ".fai"), header = FALSE, select = 1:2, col.names = c("chrom", "len"))
chrom_len <- setNames(fai$len, fai$chrom)
miss_chr <- setdiff(unique(PK$chrom), names(chrom_len))
if (length(miss_chr)) stop("peak contig(s) absent from the genome index: ", paste(miss_chr, collapse = ", "))

# Each distinct (peak, window start) is fetched once.
key_mat <- (row(REGSTART) - 1) * NB + REGSTART            # numeric, peak-major
ukey <- sort(unique(as.vector(key_mat)))
u_pk <- as.integer(ukey %/% NB) + 1L
u_sb <- as.integer(ukey %% NB)
U <- data.table(pk = u_pk, chrom = PK$chrom[u_pk], start = PK$start[u_pk] + u_sb * BIN)
U[, end := pmin(start + REGION_W - 1L, as.integer(chrom_len[chrom]))]
U[, name := paste0(chrom, ":", start, "-", end)]
SEQIDX <- matrix(match(as.vector(key_mat), ukey), nrow = NPK, dimnames = list(NULL, COLNAMES))
rm(key_mat, u_pk, u_sb); invisible(gc(FALSE))
say(sprintf("  %s distinct regions across %d columns (%.2f per peak)", fmt_n(nrow(U)), K + 1L, nrow(U) / NPK))

t0 <- Sys.time()
fa <- Rsamtools::FaFile(GENOME_FA)
chunks <- split(seq_len(nrow(U)), ceiling(seq_len(nrow(U)) / 200000L))
seq_parts <- lapply(chunks, function(ix) {
  Rsamtools::scanFa(fa, param = GRanges(U$chrom[ix], IRanges(U$start[ix], U$end[ix])))
})
SEQ <- do.call(c, unname(seq_parts)); rm(seq_parts)
names(SEQ) <- NULL
if (length(SEQ) != nrow(U)) stop("sequence fetch returned ", length(SEQ), " records for ", nrow(U), " regions")
af <- Biostrings::alphabetFrequency(SEQ, baseOnly = TRUE)
U[, gc := (af[, "G"] + af[, "C"]) / pmax(1, af[, "A"] + af[, "C"] + af[, "G"] + af[, "T"])]
U[, n_frac := af[, "other"] / width(SEQ)]
rm(af)
ok(sprintf("%s sequences fetched, %.1f min; GC median %.3f; regions over 10%% N: %s",
           fmt_n(length(SEQ)), as.numeric(difftime(Sys.time(), t0, units = "mins")),
           stats::median(U$gc), fmt_n(sum(U$n_frac > 0.10))))

gc_for <- function(col) { g <- U$gc[SEQIDX[, col]]; g[U$n_frac[SEQIDX[, col]] > 0.10] <- NA_real_; g }

# -----------------------------------------------------------------------------
# Cell 7: Phase 5, the DA table
# -----------------------------------------------------------------------------

hdr("Phase 5: DA table")

da_path <- file.path(DA_ROOT, TISSUE, paste0("peaks_da_recomputed_", TISSUE, ".csv"))
if (!file.exists(da_path)) stop("not found: ", da_path, "\n  run ARC_10 on ", TISSUE, " first (full run, not a subset)")
DA <- fread(da_path, select = c("contrast", "celltype", "peak_id", "pb_logFC", "pb_logCPM",
                                "pb_p_val", "pb_fdr", "pb_tested", "called_pb", "pb_direction",
                                "pb_evidence"))
if (!"called_pb" %in% names(DA)) stop("peaks_da_recomputed has no called_pb column; rerun the current ARC_10")
DA[, pk := match(peak_id, peak_names)]
if (anyNA(DA$pk)) stop(sum(is.na(DA$pk)), " peak ids in the DA table are not in the object")
ok(sprintf("%s rows, %d groups, %s peaks in a motif set", fmt_n(nrow(DA)),
           uniqueN(DA[, .(contrast, celltype)]), fmt_n(sum(DA$called_pb))))

# -----------------------------------------------------------------------------
# Cell 8: the set builder
# -----------------------------------------------------------------------------

MANIFEST <- list(); MEMBERS <- list()

# A seed that depends only on the set's name, so a set comes out the same in a
# full run and in an --only run.
seed_for <- function(set_id) {
  v <- utf8ToInt(set_id)
  as.integer((SEED + sum(v * seq_along(v))) %% 2147483647)
}

# fg, pool: peak indices. col: which window column to use. acc: accessibility
# covariate, a vector over all peaks (NA where undefined).
build_set <- function(set_id, src, tier, celltype, contrast, direction, fg, pool, col, acc,
                      acc_name, note = "") {
  gg <- CONTRAST_GROUPS[[contrast]]
  gc <- gc_for(col)
  fg <- unique(fg); pool <- setdiff(unique(pool), fg)
  n_fg_in <- length(fg)
  fg   <- fg[!is.na(gc[fg]) & !is.na(acc[fg])]
  pool <- pool[!is.na(gc[pool]) & !is.na(acc[pool])]
  n_fg <- length(fg)
  unlink(file.path(SET_DIR, paste0(set_id, ".", c("fg", "bg", "ctrl"), ".fa")))
  mrow <- data.table(set_id = set_id, source = src, tier = tier, tissue = TISSUE,
                    contrast = contrast, celltype = celltype, direction = direction,
                    higher_in = if (direction == "up") gg[1] else if (direction == "down") gg[2] else NA_character_,
                    n_fg = n_fg, n_fg_dropped_no_covariate = n_fg_in - n_fg, n_pool = length(pool),
                    n_fg_tested = 0L, n_fg_untested = n_fg, fg_kept_frac = 0,
                    n_bg = 0L, n_ctrl = 0L, bg_ratio = NA_integer_, match_status = "unmatched",
                    fg_gc = NA_real_, bg_gc = NA_real_, ctrl_gc = NA_real_,
                    fg_acc = NA_real_, bg_acc = NA_real_, ctrl_acc = NA_real_, acc_smd = NA_real_,
                    fg_promoter = NA_real_, bg_promoter = NA_real_, ctrl_promoter = NA_real_,
                    fg_own_window = NA_real_, accessibility_covariate = acc_name,
                    balanced = NA, runnable = FALSE, why_not = "",
                    fg_fa = "", bg_fa = "", ctrl_fa = "", note = note)
  if (n_fg == 0L || !length(pool)) {
    mrow[, why_not := if (n_fg == 0L) "empty foreground" else "empty background pool"]
    MANIFEST[[set_id]] <<- mrow
    return(invisible(NULL))
  }

  # Strata from the FOREGROUND's own distribution, so the background is drawn to
  # look like it.
  inner <- function(x, n) unique(stats::quantile(x, seq(0, 1, length.out = n + 1L), names = FALSE)[-c(1L, n + 1L)])
  gb <- c(-Inf, inner(gc[fg], N_GC_BINS), Inf)
  ab <- c(-Inf, inner(acc[fg], N_ACC_BINS), Inf)
  s_fg   <- paste(findInterval(gc[fg], gb), findInterval(acc[fg], ab), CLASS[fg])
  s_pool <- paste(findInterval(gc[pool], gb), findInterval(acc[pool], ab), CLASS[pool])

  # One ratio for the whole set. Each tested foreground region costs r + 1 pool
  # regions of its own stratum: r for the background, 1 for the control.
  nf <- table(s_fg); av <- table(s_pool)
  S <- data.table(s = names(nf), n = as.integer(nf))
  S[, a := as.integer(av)[match(s, names(av))]]
  S[is.na(a), a := 0L]
  keep_at <- function(r) pmin(S$n, S$a %/% (r + 1L))
  ratios <- seq.int(BG_RATIO, 1L)
  kept <- vapply(ratios, function(r) sum(keep_at(r)) / n_fg, numeric(1))
  hit <- which(kept >= FG_KEEP_TARGET)
  r <- if (length(hit)) ratios[hit[1]] else 1L
  S[, k := keep_at(r)]
  kept_frac <- sum(S$k) / n_fg
  status <- if (kept_frac >= FG_KEEP_TARGET) "full" else if (kept_frac >= FG_KEEP_MIN) "trimmed" else "unmatched"

  set.seed(seed_for(set_id))
  FD <- data.table(pk = fg, s = s_fg, u = stats::runif(n_fg))
  FD[, k := S$k[match(s, S$s)]]
  FD[, rk := frank(u, ties.method = "first"), by = s]
  fg_keep <- FD[rk <= k, pk]
  fg_drop <- FD[rk > k, pk]
  PD <- data.table(pk = pool, s = s_pool, u = stats::runif(length(pool)))
  PD[, k := S$k[match(s, S$s)]]
  PD <- PD[!is.na(k) & k > 0L]
  PD[, rk := frank(u, ties.method = "first"), by = s]
  ctrl <- PD[rk <= k, pk]
  bg   <- PD[rk > k & rk <= k * (r + 1L), pk]

  write_fa <- function(pks, role) {
    ix <- SEQIDX[pks, col]
    s <- SEQ[ix]
    names(s) <- paste0(peak_names[pks], "::", U$name[ix])
    f <- file.path(SET_DIR, paste0(set_id, ".", role, ".fa"))
    Biostrings::writeXStringSet(s, f)
    f
  }
  f_fg <- if (length(fg_keep)) write_fa(fg_keep, "fg") else ""
  f_bg <- if (length(bg)) write_fa(bg, "bg") else ""
  f_ct <- if (length(ctrl)) write_fa(ctrl, "ctrl") else ""

  mem <- function(pks, role) {
    if (!length(pks)) return(NULL)
    data.table(set_id = set_id, role = role, peak_id = peak_names[pks],
               region = U$name[SEQIDX[pks, col]], gc = round(gc[pks], 4),
               accessibility = round(acc[pks], 4), region_class = CLASS[pks],
               own_window = OWN[pks, col])
  }
  MEMBERS[[set_id]] <<- rbind(mem(fg_keep, "fg"), mem(fg_drop, "fg_untested"), mem(bg, "bg"), mem(ctrl, "ctrl"))

  mean_or_na <- function(x) if (length(x)) mean(x) else NA_real_
  d_gc   <- mean_or_na(gc[fg_keep]) - mean_or_na(gc[bg])
  d_prom <- mean_or_na(CLASS[fg_keep] == "promoter") - mean_or_na(CLASS[bg] == "promoter")
  sd_acc <- if (length(fg_keep) > 1L) stats::sd(acc[fg_keep]) else NA_real_
  smd    <- if (is.na(sd_acc) || sd_acc == 0) 0 else (mean_or_na(acc[fg_keep]) - mean_or_na(acc[bg])) / sd_acc
  bal    <- length(bg) > 0L && abs(d_gc) <= BAL_GC && abs(d_prom) <= BAL_PROM && abs(smd) <= BAL_ACC_SMD
  # Named apart from the columns they fill: inside mrow[...] a bare column name wins.
  is_runnable <- length(fg_keep) >= MIN_FOREGROUND && status != "unmatched"
  why <- if (is_runnable) "" else if (status == "unmatched") {
    sprintf("only %.0f%% of the foreground has comparable background", 100 * kept_frac)
  } else sprintf("tested foreground under %d", MIN_FOREGROUND)

  mrow[, `:=`(n_fg_tested = length(fg_keep), n_fg_untested = length(fg_drop), fg_kept_frac = round(kept_frac, 4),
             n_bg = length(bg), n_ctrl = length(ctrl), bg_ratio = as.integer(r), match_status = status,
             fg_gc = round(mean_or_na(gc[fg_keep]), 4), bg_gc = round(mean_or_na(gc[bg]), 4),
             ctrl_gc = round(mean_or_na(gc[ctrl]), 4),
             fg_acc = round(mean_or_na(acc[fg_keep]), 4), bg_acc = round(mean_or_na(acc[bg]), 4),
             ctrl_acc = round(mean_or_na(acc[ctrl]), 4), acc_smd = round(smd, 3),
             fg_promoter = round(mean_or_na(CLASS[fg_keep] == "promoter"), 4),
             bg_promoter = round(mean_or_na(CLASS[bg] == "promoter"), 4),
             ctrl_promoter = round(mean_or_na(CLASS[ctrl] == "promoter"), 4),
             fg_own_window = round(mean_or_na(OWN[fg_keep, col]), 4),
             balanced = bal, runnable = is_runnable, why_not = why,
             fg_fa = f_fg, bg_fa = f_bg, ctrl_fa = f_ct)]
  MANIFEST[[set_id]] <<- mrow
  invisible(NULL)
}

acc_vec <- function(pk, value) { v <- rep(NA_real_, NPK); v[pk] <- value; v }
keep_token <- function(tok) !length(ONLY) || tok %in% ONLY

# -----------------------------------------------------------------------------
# Cell 9: Phase 6, our sets
# -----------------------------------------------------------------------------

hdr("Phase 6: our sets (per-animal layer, called_pb)")

for (con in intersect(CONTRASTS[[TISSUE]], unique(DA$contrast))) {
  toks <- unique(DA[contrast == con & called_pb == TRUE, celltype])
  toks <- c(intersect(ALL_TOKENS, toks), setdiff(toks, ALL_TOKENS))
  for (tok in toks) {
    if (!keep_token(tok)) next
    d <- DA[contrast == con & celltype == tok & pb_tested == TRUE]
    is_all <- tok %in% ALL_TOKENS
    col <- if (is_all) ALLCOL else match(tok, COLNAMES)
    if (is.na(col)) { wrn(paste0(tok, ": not a cell type in the object; skipped")); next }
    acc <- acc_vec(d$pk, d$pb_logCPM)
    pool <- d[pb_p_val > BG_MIN_P, pk]
    for (dr in c("up", "down")) {
      build_set(set_id = paste("ours", tok, con, dr, sep = "__"), src = "ours",
                tier = if (is_all) 1L else 2L, celltype = tok, contrast = con, direction = dr,
                fg = d[called_pb == TRUE & pb_direction == dr, pk], pool = pool, col = col,
                acc = acc, acc_name = "pb_logCPM",
                note = if (is_all) unname(SET_NOTES[tok]) else "nominal set: p < 0.05 and |log2FC| > 0.25, not significant peaks")
    }
  }
}
ok(sprintf("%d of our sets built", length(MANIFEST)))

# -----------------------------------------------------------------------------
# Cell 10: Phase 7, the vendor's sets
# -----------------------------------------------------------------------------

n_before_vendor <- length(MANIFEST)
if (DO_VENDOR) {
  hdr("Phase 7: vendor sets (cell-level)")
  vp_path <- file.path(TIDY_DIR, "peaks_da.csv")
  if (!file.exists(vp_path)) stop("not found: ", vp_path)
  V <- fread(vp_path)[tissue == TISSUE]
  if (!nrow(V)) {
    wrn(paste0("peaks_da.csv has no rows for ", TISSUE))
  } else {
    # Their id to our peak: same peak under the measured convention first, any
    # overlapping peak of ours second.
    V[, pk := match(paste0(chrom, "-", start + VENDOR_START_SHIFT, "-", end), peak_names)]
    n_same <- sum(!is.na(V$pk))
    miss <- which(is.na(V$pk))
    if (length(miss)) {
      pk_gr <- GRanges(PK$chrom, IRanges(PK$start, PK$end))
      hit <- findOverlaps(GRanges(V$chrom[miss], IRanges(V$start[miss] + VENDOR_START_SHIFT, V$end[miss])),
                          pk_gr, select = "first")
      V[miss, pk := hit]
    }
    say(sprintf("  %s vendor rows: %s the same peak as ours, %s mapped by overlap, %s unmapped and dropped",
                fmt_n(nrow(V)), fmt_n(n_same), fmt_n(sum(!is.na(V$pk)) - n_same), fmt_n(sum(is.na(V$pk)))))
    V <- V[!is.na(pk) & !is.na(atac_log2FC)]

    for (con in intersect(CONTRASTS[[TISSUE]], unique(V$contrast))) {
      id1 <- VENDOR_IDENT1[[TISSUE]][con]
      if (is.null(id1) || is.na(id1)) {
        wrn(sprintf("%s: the vendor's ident.1 has not been measured for this contrast, so the", con))
        say("          direction of their fold change would be a guess. No vendor sets written.")
        say("          Run ARC_09 on this tissue and add the answer to VENDOR_IDENT1.")
        next
      }
      gg <- CONTRAST_GROUPS[[con]]
      flip <- unname(id1) != gg[1]            # their positive is our "down"
      Vc <- V[contrast == con]
      Vc[, direction := fifelse((atac_log2FC > 0) != flip, "up", "down")]
      # Two vendor peaks can land on one of ours; keep the stronger.
      setorder(Vc, celltype, pk, atac_p_val)
      Vc <- Vc[!duplicated(Vc[, .(celltype, pk)])]
      subh(sprintf("%s  (vendor ident.1 = %s; 'up' = higher in %s)", con, id1, gg[1]))

      for (tok in sort(unique(Vc$celltype))) {
        if (!keep_token(tok)) next
        col <- match(tok, COLNAMES)
        if (is.na(col)) { wrn(paste0(tok, ": vendor cell type not in the object; skipped")); next }
        vt <- Vc[celltype == tok]
        acc <- pct_max_for(tok, gg)
        pool <- setdiff(which(!is.na(acc) & acc >= VENDOR_MIN_PCT), vt$pk)
        for (kind in c("vendor_all", "vendor_sig")) {
          sel <- if (kind == "vendor_all") vt else vt[atac_p_val_adj < VENDOR_P_ADJ]
          for (dr in c("up", "down")) {
            build_set(set_id = paste(kind, tok, con, dr, sep = "__"), src = kind, tier = 2L,
                      celltype = tok, contrast = con, direction = dr,
                      fg = sel[direction == dr, pk], pool = pool, col = col, acc = acc,
                      acc_name = "max detection fraction of the two groups",
                      note = if (kind == "vendor_all") "cell-level; every delivered row, not significance-filtered"
                             else "cell-level; vendor p_val_adj < 0.05")
          }
        }
      }

      # Pooled across cell types, for the top tier. A peak that goes up in one
      # cell type and down in another is dropped from both.
      if (!length(ONLY)) {
        for (kind in c("vendor_all", "vendor_sig")) {
          sel <- if (kind == "vendor_all") Vc else Vc[atac_p_val_adj < VENDOR_P_ADJ]
          up <- unique(sel[direction == "up", pk]); dn <- unique(sel[direction == "down", pk])
          both <- intersect(up, dn)
          pool <- setdiff(seq_len(NPK), unique(Vc$pk))
          for (dr in c("up", "down")) {
            build_set(set_id = paste(kind, "ALL_pooled", con, dr, sep = "__"), src = kind, tier = 1L,
                      celltype = "ALL_pooled", contrast = con, direction = dr,
                      fg = setdiff(if (dr == "up") up else dn, both), pool = pool, col = ALLCOL,
                      acc = ALLDET, acc_name = "detection fraction over all cells",
                      note = sprintf("cell-level; union across cell types; %s peak(s) with conflicting direction removed",
                                     fmt_n(length(both))))
          }
        }
      }
    }
  }
  ok(sprintf("%d vendor sets built", length(MANIFEST) - n_before_vendor))
}

# -----------------------------------------------------------------------------
# Cell 11: Phase 8, named peaks, whole, for site maps
# -----------------------------------------------------------------------------

hdr("Phase 8: named peaks for site maps")

vw_path <- file.path(ANN_ROOT, TISSUE, paste0("peak_gene_vendor_window_", TISSUE, ".csv"))
if (length(NAMED_GENES[[TISSUE]]) && file.exists(vw_path)) {
  VW <- fread(vw_path)[toupper(symbol) %in% toupper(NAMED_GENES[[TISSUE]])]
  if (nrow(VW)) {
    VW[, pk := match(peak_id, peak_names)]
    VW <- VW[!is.na(pk)]
    s <- Rsamtools::scanFa(fa, param = GRanges(PK$chrom[VW$pk], IRanges(PK$start[VW$pk], PK$end[VW$pk])))
    names(s) <- sprintf("%s::%s::%s::%+dbp_from_gene_TSS", VW$peak_id, VW$symbol, VW$region_class,
                        VW$dist_to_gene_tss_bp)
    f <- file.path(OUT_DIR, paste0("named_peaks_", TISSUE, ".fa"))
    Biostrings::writeXStringSet(s, f)
    ok(sprintf("%d whole peaks for %s written to %s", length(s),
               paste(unique(VW$symbol), collapse = ", "), f))
    for (i in seq_len(nrow(VW))) {
      say(sprintf("    %-8s %s  %s  %+d bp from the gene TSS", VW$symbol[i], VW$peak_id[i],
                  VW$region_class[i], VW$dist_to_gene_tss_bp[i]))
    }
  } else say("  none of the named genes has a peak in its window")
} else say("  no named genes for this tissue, or ARC_11's vendor-window table is missing")

# -----------------------------------------------------------------------------
# Cell 12: write and summarise
# -----------------------------------------------------------------------------

hdr("Output")

man <- rbindlist(MANIFEST, use.names = TRUE, fill = TRUE)
if (!nrow(man)) stop("no set was built")
dump_csv(man, "motif_sets")
dump_csv(rbindlist(MEMBERS, use.names = TRUE, fill = TRUE), "motif_set_members")

# The columns ARC_14 reads, tab-separated and with no free text, so a shell
# script can parse it.
run_list <- man[, .(set_id, source, tier, celltype, contrast, direction,
                    runnable = fifelse(runnable, "yes", "no"), match_status,
                    balanced = fifelse(is.na(balanced), "NA", fifelse(balanced, "yes", "no")),
                    n_fg_tested, n_bg, n_ctrl, fg_fa, bg_fa, ctrl_fa)]
run_list_path <- file.path(OUT_DIR, paste0("motif_run_list_", TISSUE, TAG, ".tsv"))
fwrite(run_list, run_list_path, sep = "\t", quote = FALSE)
say(sprintf("    wrote %s  (%s rows)", run_list_path, fmt_n(nrow(run_list))))

subh("sets")
say("  fg = foreground regions in the set / of those, tested. bg, ctrl = regions drawn.")
say("  r = background regions per tested foreground region, the same in every stratum.")
say("  gc, acc, prom = tested foreground mean against background mean. own = share of the")
say("  tested foreground placed from the cell type's own insertions.")
say("  status: full, trimmed (part of the foreground had no comparable background and is")
say("  not tested), unmatched or small (not runnable). '*' = runs, but not balanced.")
say(sprintf("  %-52s %6s %6s %7s %6s %2s  %-12s %-12s %-10s %4s %s", "set", "fg", "tested", "bg", "ctrl", "r",
            "gc fg/bg", "acc fg/bg", "prom fg/bg", "own", "status"))
for (i in seq_len(nrow(man))) {
  r <- man[i]
  st <- if (isTRUE(r$runnable)) paste0(r$match_status, if (isTRUE(r$balanced)) "" else " *")
        else if (r$match_status == "unmatched") "UNMATCHED" else "SMALL"
  say(sprintf("  %-52s %6s %6s %7s %6s %2s  %.3f/%.3f  %5.2f/%5.2f  %.2f/%.2f  %3.0f%% %s",
              r$set_id, fmt_n(r$n_fg), fmt_n(r$n_fg_tested), fmt_n(r$n_bg), fmt_n(r$n_ctrl),
              if (is.na(r$bg_ratio)) "-" else as.character(r$bg_ratio),
              r$fg_gc, r$bg_gc, r$fg_acc, r$bg_acc, r$fg_promoter, r$bg_promoter,
              100 * r$fg_own_window, st))
}
say("")
say(sprintf("  %d sets: %d full, %d trimmed, %d not runnable", nrow(man),
            sum(man$runnable & man$match_status == "full"), sum(man$runnable & man$match_status == "trimmed"),
            sum(!man$runnable)))
not_run <- man[runnable == FALSE]
if (nrow(not_run)) {
  wrn(sprintf("%d set(s) not runnable:", nrow(not_run)))
  for (i in seq_len(nrow(not_run))) say(sprintf("          %-52s fg %s, tested %s: %s", not_run$set_id[i],
                                                 fmt_n(not_run$n_fg[i]), fmt_n(not_run$n_fg_tested[i]),
                                                 not_run$why_not[i]))
}
trm <- man[runnable == TRUE & match_status == "trimmed"]
if (nrow(trm)) {
  wrn("trimmed sets: the result describes the tested part of the foreground only:")
  for (i in seq_len(nrow(trm))) say(sprintf("          %-52s %s of %s tested (%.0f%%)", trm$set_id[i],
                                             fmt_n(trm$n_fg_tested[i]), fmt_n(trm$n_fg[i]),
                                             100 * trm$fg_kept_frac[i]))
}
imb <- man[runnable == TRUE & !(balanced %in% TRUE)]
if (nrow(imb)) {
  wrn(sprintf("runnable sets still off by over %.2f in GC, %.2f in promoter share, or %.2f sd in accessibility:",
              BAL_GC, BAL_PROM, BAL_ACC_SMD))
  for (i in seq_len(nrow(imb))) say(sprintf("          %-52s gc %+.3f, prom %+.3f, acc %+.2f sd", imb$set_id[i],
                                             imb$fg_gc[i] - imb$bg_gc[i],
                                             imb$fg_promoter[i] - imb$bg_promoter[i], imb$acc_smd[i]))
} else ok("every runnable set's background is within tolerance on GC, promoter share and accessibility")

writeLines(c(
  "ARC_13_motif_regions manifest",
  paste0("tissue:        ", TISSUE),
  paste0("written:       ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("subset run:    ", SUBSET_RUN),
  paste0("region:        ", REGION_W, " bp at the insertion maximum (", BIN, " bp bins); a cell type places its own"),
  paste0("               window when it has at least ", MIN_CUTS_CT, " insertions in the peak, else the pooled window"),
  "our sets:      called_pb from ARC_10 (pb_p_val < 0.05 and |pb_logFC| > 0.25), by direction; NOMINAL sets",
  paste0("vendor sets:   all delivered rows, and p_val_adj < ", VENDOR_P_ADJ, "; cell-level; vendor start + ",
         VENDOR_START_SHIFT, " = ours"),
  paste0("background:    ours, tested and pb_p_val > ", BG_MIN_P, "; vendor, detection >= ", VENDOR_MIN_PCT,
         " and absent from their table"),
  paste0("matching:      GC (", N_GC_BINS, " bins) x accessibility (", N_ACC_BINS, " bins) x promoter/distal; one ratio per set,"),
  paste0("               the largest of ", BG_RATIO, "..1 that keeps ", 100 * FG_KEEP_TARGET, "% of the foreground; foreground with no"),
  paste0("               comparable background is left out of the test (fg_untested); under ", 100 * FG_KEEP_MIN, "% kept = not runnable"),
  "control:       one region per tested foreground region, same strata, disjoint from the background",
  "class:         ARC_11 promoter rule, whole-peak level",
  paste0("sets:          ", nrow(man), " (", sum(man$runnable), " runnable: ",
         sum(man$runnable & man$match_status == "full"), " full, ",
         sum(man$runnable & man$match_status == "trimmed"), " trimmed)"),
  paste0("run list:      ", run_list_path),
  paste0("FASTA files:   ", SET_DIR)
), file.path(OUT_DIR, paste0("MANIFEST_", TISSUE, TAG, ".txt")))

hdr("Done")
say(sprintf("  %d sets, %d runnable", nrow(man), sum(man$runnable)))
say(sprintf("  elapsed: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
say(sprintf("  output:  %s", OUT_DIR))
say("")
say("  motif_run_list is what ARC_14 reads: one row per set with its three FASTA files.")
say("  Check Phase 2b and the gc / acc / prom columns before trusting any motif result:")
say("  a background that does not resemble its foreground makes enrichment out of the difference.")
invisible(gc(FALSE))
