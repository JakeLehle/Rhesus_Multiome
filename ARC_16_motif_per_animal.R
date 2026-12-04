#!/usr/bin/env Rscript
# =============================================================================
# ARC_16_motif_per_animal.R  <Brain|Colon>  [--motifs=NAME,NAME,...]
#
# The per-animal check on the motif families ARC_15 reported. For each motif
# and each cell type it gives ONE NUMBER PER LIBRARY: how much of that
# library's signal sits in peaks carrying the motif, against matched peaks.
# Eight values, four against four, and every way of relabelling the animals.
#
#   sbatch --job-name=arc16_brain --partition=normal --cpus-per-task=4 --mem=200G \
#          --time=04:00:00 \
#          --output=/master/jlehle/WORKING/LOGS/arc16_per_animal_Brain_%j.out \
#          --wrap="source /master/jlehle/anaconda3/bin/activate multiome_R && \
#                  Rscript /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_16_motif_per_animal.R Brain"
#
# READS   02_arc/15_motif_summary/<tissue>/score_motifs_<tissue>.csv   (ARC_15)
#         02_arc/04_objects/<tissue>/seurat_<tissue>_rebuilt.rds       (ATAC counts)
#         02_arc/13_motif_regions/<tissue>/pileup_cache_<tissue>_bin50_w200_min100.rds
#         /master/jlehle/WORKING/REFS/Mmul8/genome.fa
#         /master/jlehle/WORKING/REFS/Mmul8/jaspar_core_vertebrates.meme
# WRITES  only into 02_arc/16_motif_per_animal/<tissue>/
#           motif_sites_<tissue>.csv              how many peaks carry each motif
#           motif_scores_per_animal_<tissue>.csv  one row per motif x cell type x library
#           motif_score_tests_<tissue>.csv        one row per motif x cell type x contrast
#
# -----------------------------------------------------------------------------
# WHY
# -----------------------------------------------------------------------------
#
# SEA (ARC_14) counts peaks: "the peaks called up are enriched for CTCF sites".
# That is a property of a peak set drawn from eight libraries. One or two
# libraries that differ at CTCF sites would produce the same enrichment. The
# negative control cannot see this, because it tests peaks that do not differ
# between the groups. This script asks the question with the animal as the
# unit, which is the only unit the design has.
#
# -----------------------------------------------------------------------------
# WHAT IS COMPUTED
# -----------------------------------------------------------------------------
#
# SITES   Each motif is scanned across the pooled 200 bp region of every peak
#         (the window ARC_13 placed at the insertion maximum, all cells). A
#         site is a position scoring above the motif's own threshold, set so
#         that 1 position in 10,000 of these sequences passes (SITE_P), the
#         same stringency as FIMO's p < 1e-4 but measured on this sequence.
#         A peak "carries" the motif if it has at least one site on either
#         strand.
#
# SCORE   Per cell type, counts are summed per library. For a motif:
#           deviation(library) = (counts in motif peaks - expected) / expected
#         where expected is that library's depth times the motif peaks' share
#         of all counts. The same is computed for N_BG_ITER sets of peaks
#         matched to the motif peaks on GC and accessibility, and their mean is
#         subtracted (the chromVAR bias correction, done here per library):
#           score(library) = deviation - mean(deviation of matched sets)
#         Positive = this library has more of its signal at the motif's peaks
#         than the average library, beyond what GC and accessibility explain.
#
#         ALL_adjusted_2stage   the mean of a library's scores over the cell
#                               types that every library has, so each library
#                               averages over the same cell types
#         ALL_bulk              all cells of the library summed, composition
#                               included (the SOX positive control lives here)
#
# TEST    group_1 minus group_2 on the library scores, with
#           p_exact   every relabelling of the libraries that keeps the group
#                     sizes. With 4 against 4 there are 70, so the smallest
#                     possible two-sided p is 2/70 = 0.029. This is the
#                     relabelled-animal check, done at the motif level.
#           p_welch   a Welch t test, descriptive.
#           separated every library of one group above every library of the other
#           loo_same_sign  the sign of the difference survives leaving out any
#                     one library. FALSE = one animal carries it.
#
# TWO THINGS TO KEEP IN MIND
#   The score uses EVERY accessible peak that carries the motif, not only the
#   peaks ARC_10 called. Scoring the called peaks would be circular: they were
#   selected for differing between the groups.
#   Scores are relative to a library's depth, so they are not independent of
#   each other. If one large class of peaks is higher in some libraries, the
#   other classes come out lower in those libraries (on a mock with a planted
#   CTCF effect, an unrelated motif "separated" the other way). A table where
#   many unrelated motifs separate says the libraries differ globally. It does
#   not say each of those motifs is regulated.
#
# PRESPECIFIED  The family x cell type x direction combinations ARC_15 reported
#         are the tests this was run for; "agrees" says whether the per-animal
#         difference has the sign SEA's set implied. Every other row is
#         exploratory. With eight animals nothing here survives a correction
#         over many tests: read the eight values, not only the p.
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
OBJ_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "04_objects")
REG_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "13_motif_regions")
SUM_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "15_motif_summary")
OUT_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "16_motif_per_animal")
GENOME_FA  <- "/master/jlehle/WORKING/REFS/Mmul8/genome.fa"
MOTIF_DB   <- "/master/jlehle/WORKING/REFS/Mmul8/jaspar_core_vertebrates.meme"

ANIMAL_ARM <- c("40872" = "THC/CBD", "40874" = "THC/CBD",
                "40877" = "THC/CBD", "40878" = "THC/CBD",
                "40873" = "VEH",     "40875" = "VEH",
                "40876" = "VEH",     "40879" = "VEH")
CONTRASTS <- list(Brain = c("THCCBD_vs_VEH"),
                  Colon = c("VEH_vs_THCCBD", "VEH_vs_Pre", "THCCBD_vs_Pre"))
# c(group_1, group_2); a positive difference means higher in group_1, as everywhere.
CONTRAST_GROUPS <- list(THCCBD_vs_VEH = c("THCCBD", "VEH"),
                        VEH_vs_THCCBD = c("THCCBD", "VEH"),
                        VEH_vs_Pre    = c("VEH", "Pre"),
                        THCCBD_vs_Pre = c("THCCBD", "Pre"))

# The region: must match ARC_13, whose cache is read.
BIN      <- 50L
REGION_W <- 200L
CACHE_NAME <- "pileup_cache_%s_bin50_w200_min100.rds"

# Sites.
SITE_P        <- 1e-4      # share of positions allowed to pass a motif's threshold
THR_SAMPLE_BP <- 5e6       # sequence sampled to set each threshold
PSEUDO        <- 0.01      # added to each letter probability before the log-odds

# Scores.
MIN_CELLS      <- 10L      # a cell type x library needs this many cells to get a score
MIN_LIBS_GROUP <- 3L       # libraries per group needed for a test
MIN_PEAK_COUNT <- 10L      # a peak needs this many counts in the cell type to be used
N_GC_BINS      <- 10L
N_ACC_BINS     <- 10L
N_BG_ITER      <- 50L
MIN_MOTIF_PEAKS <- 50L     # fewer motif peaks than this in a cell type: no score

TOK_ADJ  <- "ALL_adjusted_2stage"
TOK_BULK <- "ALL_bulk"
SEED <- 20261116L

# -----------------------------------------------------------------------------
# Cell 2: arguments and plumbing
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: ARC_16_motif_per_animal.R <Brain|Colon> [--motifs=NAME,NAME,...]")
TISSUE <- args[1]
if (!TISSUE %in% names(CONTRASTS)) stop("tissue must be Brain or Colon")
.mot <- grep("^--motifs=", args[-1], value = TRUE)
.unk <- setdiff(args[-1], .mot)
if (length(.unk)) stop("unrecognised argument(s): ", paste(.unk, collapse = ", "))
EXTRA_MOTIFS <- if (length(.mot)) {
  g <- unlist(strsplit(base::sub("^--motifs=", "", .mot[1]), ",", fixed = TRUE)); trimws(g[nzchar(g)])
} else character(0)

say  <- function(...) cat(paste0(..., "\n"))
hdr  <- function(x) { say(""); say(strrep("=", 76)); say(x); say(strrep("=", 76)) }
subh <- function(x) { say(""); say(paste0("--- ", x, " ---")) }
ok   <- function(x) say(paste0("  [ok]    ", x))
wrn  <- function(x) say(paste0("  [warn]  ", x))
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)

for (p in c("Rsamtools", "Biostrings")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("package ", p, " is not installed in this environment")
}
OUT_DIR <- file.path(OUT_ROOT, TISSUE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dump_csv <- function(dt, stem) {
  p <- file.path(OUT_DIR, paste0(stem, "_", TISSUE, ".csv"))
  fwrite(dt, p)
  say(sprintf("    wrote %s  (%s rows)", p, fmt_n(nrow(dt))))
  invisible(p)
}

t_start <- Sys.time()
hdr(paste0("ARC_16_motif_per_animal : ", TISSUE))
say(paste0("started:  ", format(t_start, "%Y-%m-%d %H:%M:%S")))
say(paste0("out:      ", OUT_DIR))
say(sprintf("sites:    1 position in %s passes each motif's threshold; a peak carries a motif with one site or more",
            fmt_n(round(1 / SITE_P))))
say(sprintf("score:    per library, against %d sets matched on GC (%d bins) x accessibility (%d bins)",
            N_BG_ITER, N_GC_BINS, N_ACC_BINS))

# -----------------------------------------------------------------------------
# Cell 3: Phase 1, the motifs to score
# -----------------------------------------------------------------------------

hdr("Phase 1: motifs")

sc_path <- file.path(SUM_ROOT, TISSUE, paste0("score_motifs_", TISSUE, ".csv"))
if (!file.exists(sc_path)) stop("not found: ", sc_path, "\n  run ARC_15 on ", TISSUE, " first")
SC <- fread(sc_path)
SC[, motif_id := as.character(motif_id)]

# The matrices, straight from the MEME file.
lines <- readLines(MOTIF_DB, warn = FALSE)
mstart <- grep("^MOTIF", lines)
mfld <- strsplit(trimws(lines[mstart]), "[[:space:]]+")
DBM <- data.table(line = mstart, motif_id = vapply(mfld, function(z) z[2], character(1)),
                  motif_name = vapply(mfld, function(z) if (length(z) >= 3) z[3] else z[2], character(1)))
read_matrix <- function(id) {
  i <- DBM[motif_id == id, line][1]
  h <- i + which(grepl("^letter-probability matrix", lines[(i + 1):min(length(lines), i + 6)]))[1]
  w <- as.integer(base::sub(".*w= *([0-9]+).*", "\\1", lines[h]))
  m <- do.call(rbind, lapply(strsplit(trimws(lines[(h + 1):(h + w)]), "[[:space:]]+"), as.numeric))
  if (ncol(m) != 4L || anyNA(m)) stop("could not read the matrix of ", id)
  t(m)                                   # 4 rows (A, C, G, T) x w columns
}
if (length(EXTRA_MOTIFS)) {
  ex <- DBM[toupper(motif_name) %in% toupper(EXTRA_MOTIFS) | motif_id %in% EXTRA_MOTIFS]
  ex <- ex[!duplicated(toupper(motif_name))]
  miss <- setdiff(toupper(EXTRA_MOTIFS), c(toupper(ex$motif_name), toupper(ex$motif_id)))
  if (length(miss)) wrn(paste0("--motifs not found in the motif file: ", paste(miss, collapse = ", ")))
  if (nrow(ex)) SC <- rbind(SC, data.table(role = "added", family = ex$motif_name, motif_id = ex$motif_id,
                                           motif_name = ex$motif_name), fill = TRUE)
}
MOTIFS <- unique(SC[, .(motif_id, motif_name, family)])
MOTIFS <- MOTIFS[!duplicated(motif_id)]
bad <- setdiff(MOTIFS$motif_id, DBM$motif_id)
if (length(bad)) stop("motif id(s) from ARC_15 not in the motif file: ", paste(bad, collapse = ", "))
PRE <- SC[role %in% c("reported", "positive_control") & !is.na(celltype),
          .(motif_id, celltype, contrast, direction, role)]
ok(sprintf("%d motifs to score, %d prespecified motif x cell type x direction tests", nrow(MOTIFS), nrow(PRE)))
for (i in seq_len(nrow(MOTIFS))) say(sprintf("    %-12s %-16s %s", MOTIFS$motif_id[i], MOTIFS$motif_name[i], MOTIFS$family[i]))

# -----------------------------------------------------------------------------
# Cell 4: Phase 2, object, libraries, counts per cell type x library
# -----------------------------------------------------------------------------

hdr("Phase 2: counts per cell type and library")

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
LAB <- if ("celltype_display" %in% names(md)) {
  lt <- unique(md[, .(celltype, d = as.character(celltype_display))]); setNames(lt$d, lt$celltype)
} else character(0)

counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "CsparseMatrix")
cn_plain <- as.character(unname(colnames(counts)))
if (!setequal(cn_plain, md$cell)) {
  both <- intersect(md$cell, cn_plain)
  wrn(sprintf("ATAC assay and metadata hold different cells; continuing on the %s in both", fmt_n(length(both))))
  md <- md[cell %in% both]
}
counts <- counts[, match(md$cell, cn_plain), drop = FALSE]
peak_names <- rownames(counts)
NPK <- length(peak_names)
rm(obj); invisible(gc(FALSE))

LIB <- unique(md[, .(sample, animal, group = cell_group)])
if (anyDuplicated(LIB$sample)) stop("a library holds cells of more than one group; this script assumes one group per library")
setorder(LIB, group, sample)
CT <- md[, .N, by = celltype][order(-N), celltype]
NCELLS <- dcast(md[, .N, by = .(celltype, sample)], celltype ~ sample, value.var = "N", fill = 0L)

# Sum over cells: peaks x (cell type x library), and peaks x library for bulk.
md[, col_key := paste(celltype, sample, sep = "|")]
keys <- unique(md$col_key)
G <- sparseMatrix(i = seq_len(nrow(md)), j = match(md$col_key, keys), x = 1, dims = c(nrow(md), length(keys)))
PB <- as.matrix(counts %*% G); colnames(PB) <- keys
GS <- sparseMatrix(i = seq_len(nrow(md)), j = match(md$sample, LIB$sample), x = 1, dims = c(nrow(md), nrow(LIB)))
PBULK <- as.matrix(counts %*% GS); colnames(PBULK) <- LIB$sample
rm(counts, G, GS); invisible(gc(FALSE))
ok(sprintf("%s peaks, %s cells, %d libraries, %d cell types", fmt_n(NPK), fmt_n(nrow(md)), nrow(LIB), length(CT)))
for (g in unique(LIB$group)) say(sprintf("    %-8s %s", g, paste(LIB[group == g, sample], collapse = ", ")))

# -----------------------------------------------------------------------------
# Cell 5: Phase 3, the pooled 200 bp region of every peak, and the motif sites
# -----------------------------------------------------------------------------

hdr("Phase 3: regions and motif sites")

cache <- file.path(REG_ROOT, TISSUE, sprintf(CACHE_NAME, TISSUE))
if (!file.exists(cache)) stop("not found: ", cache, "\n  run ARC_13 on ", TISSUE, " first")
cc <- readRDS(cache)
if (!identical(cc$peak_names, peak_names)) stop("the ARC_13 cache was made for a different peak set; rerun ARC_13 with --refresh-pileup")
if (!"ALL" %in% cc$colnames) stop("the ARC_13 cache has no pooled column")
pp <- tstrsplit(peak_names, "-", fixed = TRUE)
REG <- data.table(chrom = pp[[1]], start = as.integer(pp[[2]]) + cc$REGSTART[, match("ALL", cc$colnames)] * BIN)
rm(pp, cc)
fai <- fread(paste0(GENOME_FA, ".fai"), header = FALSE, select = 1:2, col.names = c("chrom", "len"))
REG[, end := pmin(start + REGION_W - 1L, as.integer(setNames(fai$len, fai$chrom)[chrom]))]
fa <- Rsamtools::FaFile(GENOME_FA)
chunks <- split(seq_len(NPK), ceiling(seq_len(NPK) / 200000L))
SEQ <- do.call(c, unname(lapply(chunks, function(ix)
  Rsamtools::scanFa(fa, param = GRanges(REG$chrom[ix], IRanges(REG$start[ix], REG$end[ix]))))))
names(SEQ) <- NULL
if (length(SEQ) != NPK) stop("sequence fetch returned ", length(SEQ), " records for ", NPK, " peaks")
af <- Biostrings::alphabetFrequency(SEQ, baseOnly = TRUE)
GC <- (af[, "G"] + af[, "C"]) / pmax(1, rowSums(af[, c("A", "C", "G", "T")]))
BGF <- colSums(af[, c("A", "C", "G", "T")]); BGF <- BGF / sum(BGF)
ok(sprintf("%s regions of %d bp; GC median %.3f; letter frequencies A %.3f C %.3f G %.3f T %.3f",
           fmt_n(NPK), REGION_W, stats::median(GC), BGF[1], BGF[2], BGF[3], BGF[4]))

# All regions end to end. A hit is kept only if it lies inside one region.
wd <- Biostrings::width(SEQ)
reg_end <- cumsum(as.numeric(wd)); reg_first <- reg_end - wd + 1
SUBJ <- unlist(SEQ)
set.seed(SEED)
smp <- sort(sample.int(NPK, min(NPK, ceiling(THR_SAMPLE_BP / REGION_W))))
SUBJ_S <- unlist(SEQ[smp])
rm(SEQ, af); invisible(gc(FALSE))

log_odds <- function(prob) {
  p <- (prob + PSEUDO) / (1 + 4 * PSEUDO)
  m <- log2(p / BGF)
  rownames(m) <- c("A", "C", "G", "T")
  m
}
rev_comp <- function(m) { r <- m[4:1, ncol(m):1, drop = FALSE]; rownames(r) <- c("A", "C", "G", "T"); r }
HAS <- matrix(FALSE, nrow = NPK, ncol = nrow(MOTIFS), dimnames = list(NULL, MOTIFS$motif_id))
SITES <- vector("list", nrow(MOTIFS))
for (j in seq_len(nrow(MOTIFS))) {
  pw <- log_odds(read_matrix(MOTIFS$motif_id[j])); w <- ncol(pw)
  pos <- seq_len(length(SUBJ_S) - w + 1L)
  sc <- suppressWarnings(c(Biostrings::PWMscoreStartingAt(pw, SUBJ_S, starting.at = pos),
                           Biostrings::PWMscoreStartingAt(rev_comp(pw), SUBJ_S, starting.at = pos)))
  thr <- unname(stats::quantile(sc, 1 - SITE_P, names = FALSE))
  rm(sc)
  hit_peaks <- integer(0); n_sites <- 0L
  for (m in list(pw, rev_comp(pw))) {
    v <- suppressWarnings(Biostrings::matchPWM(m, SUBJ, min.score = thr))
    st <- BiocGenerics::start(v)
    if (!length(st)) next
    r <- findInterval(st, reg_first)
    inside <- (st + w - 1) <= reg_end[r]
    hit_peaks <- c(hit_peaks, r[inside]); n_sites <- n_sites + sum(inside)
  }
  HAS[unique(hit_peaks), j] <- TRUE
  SITES[[j]] <- data.table(motif_id = MOTIFS$motif_id[j], motif_name = MOTIFS$motif_name[j], family = MOTIFS$family[j],
                           width = w, threshold = round(thr, 2), max_score = round(sum(apply(pw, 2, max)), 2),
                           n_sites = n_sites, n_peaks = sum(HAS[, j]), share_of_peaks = round(mean(HAS[, j]), 4),
                           gc_motif_peaks = round(mean(GC[HAS[, j]]), 3), gc_all_peaks = round(mean(GC), 3))
  say(sprintf("    %-16s width %2d  threshold %5.1f of %5.1f  %7s sites in %7s peaks (%.1f%%)  GC of those %.3f",
              MOTIFS$motif_name[j], w, thr, SITES[[j]]$max_score, fmt_n(n_sites), fmt_n(sum(HAS[, j])),
              100 * mean(HAS[, j]), mean(GC[HAS[, j]])))
}
rm(SUBJ, SUBJ_S); invisible(gc(FALSE))
SITES <- rbindlist(SITES)
dump_csv(SITES, "motif_sites")
say(sprintf("  by chance a %d bp region carries a site of a given motif about %.1f%% of the time (2 strands x %d positions x %.0e)",
            REGION_W, 100 * (1 - (1 - SITE_P)^(2 * REGION_W)), REGION_W, SITE_P))

# -----------------------------------------------------------------------------
# Cell 6: Phase 4, the score of every library, per cell type
# -----------------------------------------------------------------------------

hdr("Phase 4: per-library scores")

# X: peaks x libraries for one cell type (or bulk). Returns libraries x motifs.
score_block <- function(X, token) {
  keep <- which(rowSums(X) >= MIN_PEAK_COUNT)
  if (length(keep) < 1000L) return(NULL)
  X <- X[keep, , drop = FALSE]
  tot <- rowSums(X); depth <- colSums(X)
  gb <- findInterval(GC[keep], unique(stats::quantile(GC[keep], seq(0, 1, length.out = N_GC_BINS + 1L), names = FALSE)[-c(1L, N_GC_BINS + 1L)]))
  ab <- findInterval(log(tot), unique(stats::quantile(log(tot), seq(0, 1, length.out = N_ACC_BINS + 1L), names = FALSE)[-c(1L, N_ACC_BINS + 1L)]))
  stratum <- gb * (N_ACC_BINS + 1L) + ab
  members <- split(seq_along(keep), stratum)
  dev_of <- function(ix) {
    obs <- colSums(X[ix, , drop = FALSE])
    ex <- depth * (sum(tot[ix]) / sum(tot))
    (obs - ex) / ex
  }
  out <- list()
  for (j in seq_len(nrow(MOTIFS))) {
    ix <- which(HAS[keep, j])
    if (length(ix) < MIN_MOTIF_PEAKS) next
    set.seed(SEED + j)
    need <- table(stratum[ix])
    bgd <- vapply(seq_len(N_BG_ITER), function(b) {
      bx <- unlist(lapply(names(need), function(k) { mem <- members[[k]]; mem[sample.int(length(mem), need[[k]], replace = TRUE)] }),
                   use.names = FALSE)
      dev_of(bx)
    }, numeric(ncol(X)))
    d <- dev_of(ix)
    out[[length(out) + 1L]] <- data.table(celltype = token, motif_id = MOTIFS$motif_id[j], sample = colnames(X),
                                          n_peaks_used = length(keep), n_motif_peaks = length(ix),
                                          deviation_raw = d, deviation_bg = rowMeans(bgd),
                                          score = d - rowMeans(bgd),
                                          z = (d - rowMeans(bgd)) / pmax(apply(bgd, 1, stats::sd), 1e-9))
  }
  rbindlist(out)
}

SCORES <- list()
for (ct in CT) {
  libs_ok <- LIB$sample[vapply(LIB$sample, function(s) {
    n <- NCELLS[celltype == ct][[s]]; length(n) == 1L && n >= MIN_CELLS }, logical(1))]
  if (length(libs_ok) < 2L * MIN_LIBS_GROUP) next
  cols <- paste(ct, libs_ok, sep = "|")
  X <- PB[, cols, drop = FALSE]; colnames(X) <- libs_ok
  r <- score_block(X, ct)
  if (!is.null(r) && nrow(r)) SCORES[[ct]] <- r
}
rb <- score_block(PBULK, TOK_BULK)
if (!is.null(rb) && nrow(rb)) SCORES[[TOK_BULK]] <- rb
SCORES <- rbindlist(SCORES)
if (!nrow(SCORES)) stop("no cell type had enough libraries and motif peaks to score")

# Across cell types: each library's mean over the cell types every library has.
ct_scored <- setdiff(unique(SCORES$celltype), TOK_BULK)
n_lib_ct <- SCORES[celltype %in% ct_scored, .(n = uniqueN(sample)), by = celltype]
ct_complete <- n_lib_ct[n == nrow(LIB), celltype]
if (length(ct_complete) >= 2L) {
  adj <- SCORES[celltype %in% ct_complete, .(celltype = TOK_ADJ, n_peaks_used = NA_integer_, n_motif_peaks = NA_integer_,
                                              deviation_raw = mean(deviation_raw), deviation_bg = mean(deviation_bg),
                                              score = mean(score), z = mean(z)), by = .(motif_id, sample)]
  SCORES <- rbind(SCORES, adj, use.names = TRUE)
  ok(sprintf("across cell types: mean over %d cell types present in every library (%s)", length(ct_complete),
             paste(ct_complete, collapse = ", ")))
} else wrn("fewer than two cell types are present in every library; no across-cell-types score")
SCORES <- merge(SCORES, LIB, by = "sample", sort = FALSE)
SCORES <- merge(SCORES, MOTIFS, by = "motif_id", sort = FALSE)
SCORES[, n_cells := mapply(function(ct, s) { v <- NCELLS[celltype == ct][[s]]; if (length(v) == 1L) as.integer(v) else NA_integer_ },
                           celltype, sample, USE.NAMES = FALSE)]
setcolorder(SCORES, c("motif_id", "motif_name", "family", "celltype", "sample", "animal", "group", "n_cells"))
dump_csv(SCORES, "motif_scores_per_animal")
ok(sprintf("%d cell types scored, plus %s", length(ct_scored), paste(intersect(c(TOK_ADJ, TOK_BULK), SCORES$celltype), collapse = " and ")))

# -----------------------------------------------------------------------------
# Cell 7: Phase 5, four against four, and every relabelling
# -----------------------------------------------------------------------------

hdr("Phase 5: tests")

# v1, v2: the library scores of group_1 and group_2.
test_two <- function(v1, v2) {
  n1 <- length(v1); n2 <- length(v2); v <- c(v1, v2); n <- n1 + n2
  d <- mean(v1) - mean(v2)
  cmb <- utils::combn(n, n1)
  dp <- apply(cmb, 2, function(ix) mean(v[ix]) - mean(v[-ix]))
  loo <- c(vapply(seq_len(n1), function(i) mean(v1[-i]) - mean(v2), numeric(1)),
           vapply(seq_len(n2), function(i) mean(v1) - mean(v2[-i]), numeric(1)))
  list(diff = d, p_exact = mean(abs(dp) >= abs(d) - 1e-12), n_relabel = ncol(cmb),
       p_welch = tryCatch(stats::t.test(v1, v2)$p.value, error = function(e) NA_real_),
       separated = min(v1) > max(v2) || max(v1) < min(v2),
       loo_same_sign = all(sign(loo) == sign(d)))
}

TESTS <- list()
for (con in CONTRASTS[[TISSUE]]) {
  gg <- CONTRAST_GROUPS[[con]]
  for (ct in unique(SCORES$celltype)) for (mid in MOTIFS$motif_id) {
    d <- SCORES[celltype == ct & motif_id == mid]
    v1 <- d[group == gg[1]][order(sample)]; v2 <- d[group == gg[2]][order(sample)]
    if (nrow(v1) < MIN_LIBS_GROUP || nrow(v2) < MIN_LIBS_GROUP) next
    tt <- test_two(v1$score, v2$score)
    pr <- PRE[motif_id == mid & celltype == ct & contrast == con]
    TESTS[[length(TESTS) + 1L]] <- data.table(
      contrast = con, group_1 = gg[1], group_2 = gg[2], celltype = ct, motif_id = mid,
      n_1 = nrow(v1), n_2 = nrow(v2),
      scores_1 = paste(sprintf("%+.3f", v1$score), collapse = " "), scores_2 = paste(sprintf("%+.3f", v2$score), collapse = " "),
      libs_1 = paste(v1$sample, collapse = " "), libs_2 = paste(v2$sample, collapse = " "),
      diff = tt$diff, p_exact = tt$p_exact, n_relabel = tt$n_relabel, p_welch = tt$p_welch,
      separated = tt$separated, loo_same_sign = tt$loo_same_sign,
      prespecified = nrow(pr) > 0L,
      sea_direction = if (nrow(pr)) paste(sort(unique(pr$direction)), collapse = "+") else NA_character_,
      prespecified_role = if (nrow(pr)) pr$role[1] else NA_character_)
  }
}
TESTS <- rbindlist(TESTS)
if (!nrow(TESTS)) stop("no test could be run: not enough libraries per group")
TESTS <- merge(TESTS, MOTIFS, by = "motif_id", sort = FALSE)
TESTS[, agrees := fifelse(!prespecified | sea_direction == "down+up", NA,
                          (sea_direction == "up" & diff > 0) | (sea_direction == "down" & diff < 0))]
# Equal groups: a relabelling and its mirror image tie, so 2 of them are as extreme as any.
TESTS[, min_p_possible := fifelse(n_1 == n_2, 2, 1) / n_relabel]
disp <- function(ct) unname(ifelse(ct == TOK_ADJ, "Across cell types", ifelse(ct == TOK_BULK, "Bulk (composition)",
                            ifelse(ct %in% names(LAB), LAB[ct], gsub("_", "-", ct)))))
TESTS[, celltype_display := disp(celltype)]
setcolorder(TESTS, c("contrast", "celltype", "celltype_display", "family", "motif_name", "motif_id", "prespecified", "sea_direction", "agrees"))
TESTS[, abs_diff := abs(diff)]
setorder(TESTS, contrast, -prespecified, p_exact, -abs_diff)
dump_csv(TESTS, "motif_score_tests")

short <- function(x) base::sub(paste0("^", TISSUE, "_"), "", x)
show_tests <- function(d) {
  for (i in seq_len(nrow(d))) {
    say(sprintf("  %-18s %-22s %-5s | %s | %s | %+.3f  %5.3f  %5.3f  %-3s %-3s %s", substr(d$family[i], 1, 18),
                substr(d$celltype_display[i], 1, 22), ifelse(is.na(d$sea_direction[i]), "", d$sea_direction[i]),
                d$scores_1[i], d$scores_2[i], d$diff[i], d$p_exact[i], d$p_welch[i],
                ifelse(d$separated[i], "yes", "no"), ifelse(d$loo_same_sign[i], "yes", "NO"),
                ifelse(is.na(d$agrees[i]), "", ifelse(d$agrees[i], "agrees", "OPPOSITE"))))
  }
}
for (con in unique(TESTS$contrast)) {
  gg <- CONTRAST_GROUPS[[con]]
  tc <- TESTS[contrast == con]
  subh(sprintf("%s: prespecified tests (what ARC_15 reported)", con))
  say(sprintf("  Library scores, %s first then %s. Libraries: %s | %s", gg[1], gg[2],
              paste(short(LIB[group == gg[1], sample]), collapse = " "), paste(short(LIB[group == gg[2], sample]), collapse = " ")))
  say("  (a cell type missing a library shows fewer values; the order is the same)")
  say(sprintf("  diff = %s minus %s. exact = share of the %d relabellings at least as extreme (smallest possible %.3f).",
              gg[1], gg[2], max(tc$n_relabel), min(tc$min_p_possible)))
  say("  sep = every library of one group above every library of the other. loo = sign survives leaving any one out.")
  say("  SEA = the direction of the peak set the family was reported in; 'agrees' compares it with the sign of diff.")
  say(sprintf("  %-18s %-22s %-5s | %-31s | %-31s | %6s  %5s  %5s  %-3s %-3s", "family", "cell type", "SEA", gg[1], gg[2],
              "diff", "exact", "welch", "sep", "loo"))
  pr <- tc[prespecified == TRUE]
  if (nrow(pr)) show_tests(pr) else say("  none")
  if (nrow(pr)) {
    rp <- pr[prespecified_role == "reported" & !is.na(agrees)]
    say("")
    say(sprintf("  of %d reported tests: %d agree in sign with SEA, %d separated, %d at the smallest possible p, %d carried by one library (loo NO)",
                nrow(rp), sum(rp$agrees), sum(rp$separated), sum(rp$p_exact <= rp$min_p_possible + 1e-9), sum(!rp$loo_same_sign)))
    say(sprintf("  by chance alone about %.1f of %d would reach the smallest possible p", sum(rp$min_p_possible), nrow(rp)))
    pcx <- pr[prespecified_role == "positive_control"]
    if (nrow(pcx)) say(sprintf("  positive control (%s, %s): diff %+.3f, exact p %.3f, %s", pcx$family[1], pcx$celltype_display[1],
                               pcx$diff[1], pcx$p_exact[1], ifelse(isTRUE(pcx$agrees[1]), "agrees with SEA", "does NOT agree with SEA")))
  }
  subh(sprintf("%s: exploratory, the 15 smallest exact p among everything else", con))
  ex <- tc[prespecified == FALSE]
  if (nrow(ex)) {
    show_tests(head(ex[order(p_exact, -abs(diff))], 15L))
    say(sprintf("  %d exploratory tests in all; about %.1f expected at the smallest possible p by chance; %d observed",
                nrow(ex), sum(ex$min_p_possible), sum(ex$p_exact <= ex$min_p_possible + 1e-9)))
  } else say("  none")
}

hdr("Done")
say(sprintf("  %d motifs x %d cell types and summaries; %d tests", nrow(MOTIFS), uniqueN(SCORES$celltype), nrow(TESTS)))
say(sprintf("  elapsed: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
say(paste0("  output:  ", OUT_DIR))
say("")
say("  How to read it. A family is supported per animal when its prespecified row agrees in sign,")
say("  the two groups are separated or nearly so, and the sign survives leaving any library out.")
say("  A row that agrees in sign but rests on one library (loo NO) is that library, not the group.")
say("  Scores are relative to depth, so they move together: many unrelated motifs separating at")
say("  once says the libraries differ globally, not that each motif is regulated.")
say("  Eight animals cannot give strong p-values; this says which trends the animals share.")
