#!/usr/bin/env Rscript
# =============================================================================
# ARC_17_tf_expression.R  <Brain|Colon>  [--focus=FAMILY,FAMILY,...]
#
# A sanity check on the motif results: are the transcription factors behind
# the enriched motifs expressed in the cell types where the motifs were found,
# and does their expression differ between the groups?
#
#   sbatch --job-name=arc17_brain --partition=normal --cpus-per-task=2 --mem=64G \
#          --time=02:00:00 \
#          --output=/master/jlehle/WORKING/LOGS/arc17_tf_expression_Brain_%j.out \
#          --wrap="source /master/jlehle/anaconda3/bin/activate multiome_R && \
#                  Rscript /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_17_tf_expression.R Brain"
#
# READS   02_arc/04_objects/<tissue>/seurat_<tissue>_rebuilt.rds          (RNA counts)
#         02_arc/15_motif_summary/<tissue>/motif_results_long_<tissue>.csv (motif -> family)
#         02_arc/15_motif_summary/<tissue>/motif_families_<tissue>.csv     (what was reported, where)
#         02_arc/16_motif_per_animal/<tissue>/motif_scores_per_animal_<tissue>.csv
#         /master/jlehle/WORKING/REFS/Mmul8/ensmmug_to_symbol.tsv
#         01_tidy/*.csv   the vendor's RNA table, found by its columns (gene, celltype, rna_logFC)
# WRITES  only into 02_arc/17_tf_expression/<tissue>/
#           tf_list_<tissue>.csv                 every TF in the motif file and its RNA feature
#           tf_expression_per_animal_<tissue>.csv  one row per TF x cell type x library
#           tf_expression_tests_<tissue>.csv     one row per TF x cell type x contrast
#           tf_family_check_<tissue>.csv         one row per reported family x set: the answer
#           tf_motif_link_<tissue>.csv           TF expression against motif score, per animal
#
# -----------------------------------------------------------------------------
# THE THREE QUESTIONS
# -----------------------------------------------------------------------------
#
# 1  EXPRESSED?  The minimum. A TF cannot act where it is not expressed. A
#    family reported in a cell type should have at least one member detected
#    there (EXPR_MIN_PCT of the nuclei). A motif cannot say which member of a
#    family binds, so every member is listed and the expressed ones are the
#    candidates.
#
# 2  DIFFERENT BETWEEN THE GROUPS?  RNA summed per library, edgeR quasi-
#    likelihood, group 1 minus group 2, the same model and animal floor as the
#    ATAC test in ARC_10. Shown with the eight library values and the exact
#    relabelling p, as in ARC_16. Two FDRs: across all genes of the cell type
#    (fdr_genome) and across the TFs only (fdr_tf).
#      expected direction   motif enriched in regions MORE euchromatic in
#                           group 1: an activator higher in group 1.
#                           MORE heterochromatic: an activator lower. For the
#                           TFs in REPRESSORS the expectation is reversed.
#
# 3  DO THE ANIMALS LINE UP?  For the motifs ARC_16 scored: the TF's expression
#    in each library against that library's motif score, in the same cell
#    type. If the animals that sit apart for a motif also sit apart for the
#    TF's expression, the two are tied together animal by animal.
#
# -----------------------------------------------------------------------------
# HOW FAR IT GOES
# -----------------------------------------------------------------------------
#
#   Expression is necessary, not sufficient. Many TFs are switched after
#   translation (AP-1 by phosphorylation, nuclear receptors by ligand), and
#   CTCF is expected to be expressed everywhere and not to differ. "No
#   difference in mRNA" does not count against a TF.
#   Nuclear RNA detects TFs poorly. "Not expressed" at 10% can be a detection
#   limit, so the detection fraction is always given beside the label.
#   The same eight animals give both the ATAC and the RNA. A TF and its motif
#   differing together is consistent support, not independent replication.
#   With 8 animals the smallest possible exact p is 0.029, and a Spearman
#   correlation needs |rho| of about 0.74 to reach p < 0.05.
#   The verdict of a family counts its EXPRESSED members only.
#   The vendor's RNA tables for the cell types in VENDOR_SUSPECT were found
#   mislabelled by ARC_09; their columns are kept but flagged.
#
# Jake Lehle, 2026-11
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(data.table)
})

# -----------------------------------------------------------------------------
# Cell 1: parameters
# -----------------------------------------------------------------------------

ANALYSIS_ROOT <- "/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome_ANALYSIS"
OBJ_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "04_objects")
SUM_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "15_motif_summary")
PA_ROOT    <- file.path(ANALYSIS_ROOT, "02_arc", "16_motif_per_animal")
OUT_ROOT   <- file.path(ANALYSIS_ROOT, "02_arc", "17_tf_expression")
TIDY_DIR   <- file.path(ANALYSIS_ROOT, "01_tidy")
XWALK_TSV  <- "/master/jlehle/WORKING/REFS/Mmul8/ensmmug_to_symbol.tsv"

ANIMAL_ARM <- c("40872" = "THC/CBD", "40874" = "THC/CBD",
                "40877" = "THC/CBD", "40878" = "THC/CBD",
                "40873" = "VEH",     "40875" = "VEH",
                "40876" = "VEH",     "40879" = "VEH")
CONTRASTS <- list(Brain = c("THCCBD_vs_VEH"),
                  Colon = c("VEH_vs_THCCBD", "VEH_vs_Pre", "THCCBD_vs_Pre"))
CONTRAST_GROUPS <- list(THCCBD_vs_VEH = c("THCCBD", "VEH"),
                        VEH_vs_THCCBD = c("THCCBD", "VEH"),
                        VEH_vs_Pre    = c("VEH", "Pre"),
                        THCCBD_vs_Pre = c("THCCBD", "Pre"))

EXPR_MIN_PCT   <- 0.10     # detected in this share of the cell type's nuclei = "expressed" (as ARC_15)
MIN_CELLS      <- 10L      # a cell type x library needs this many cells
MIN_LIBS_GROUP <- 3L       # libraries per group needed for a test
P_SHOW         <- 0.05     # per-animal p below this is called "differs" in the log and the family check
MIN_LINK_LIBS  <- 6L       # libraries needed for a TF against motif-score correlation

# TFs that repress at their motif: the expected direction of expression is reversed.
REPRESSORS <- c("NR1D1", "NR1D2")
# Vendor RNA tables ARC_09 found mislabelled (brain). Their columns are kept, flagged.
VENDOR_SUSPECT <- c("Oligodendrocytes", "Interneuron")

TOK_ADJ  <- "ALL_adjusted_2stage"
TOK_BULK <- "ALL_bulk"

# -----------------------------------------------------------------------------
# Cell 2: arguments and plumbing
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: ARC_17_tf_expression.R <Brain|Colon> [--focus=FAMILY,FAMILY,...]")
TISSUE <- args[1]
if (!TISSUE %in% names(CONTRASTS)) stop("tissue must be Brain or Colon")
.foc <- grep("^--focus=", args[-1], value = TRUE)
.unk <- setdiff(args[-1], .foc)
if (length(.unk)) stop("unrecognised argument(s): ", paste(.unk, collapse = ", "))
FOCUS_ARG <- if (length(.foc)) {
  g <- unlist(strsplit(base::sub("^--focus=", "", .foc[1]), ",", fixed = TRUE)); trimws(g[nzchar(g)])
} else character(0)

say  <- function(...) cat(paste0(..., "\n"))
hdr  <- function(x) { say(""); say(strrep("=", 76)); say(x); say(strrep("=", 76)) }
subh <- function(x) { say(""); say(paste0("--- ", x, " ---")) }
ok   <- function(x) say(paste0("  [ok]    ", x))
wrn  <- function(x) say(paste0("  [warn]  ", x))
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)

if (!requireNamespace("edgeR", quietly = TRUE)) stop("package edgeR is not installed in this environment")
OUT_DIR <- file.path(OUT_ROOT, TISSUE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dump_csv <- function(dt, stem) {
  p <- file.path(OUT_DIR, paste0(stem, "_", TISSUE, ".csv"))
  fwrite(dt, p)
  say(sprintf("    wrote %s  (%s rows)", p, fmt_n(nrow(dt))))
  invisible(p)
}

t_start <- Sys.time()
hdr(paste0("ARC_17_tf_expression : ", TISSUE))
say(paste0("started:  ", format(t_start, "%Y-%m-%d %H:%M:%S")))
say(paste0("out:      ", OUT_DIR))
say(sprintf("expressed = detected in at least %.0f%% of the cell type's nuclei; test = edgeR QL on libraries, as ARC_10",
            100 * EXPR_MIN_PCT))

# -----------------------------------------------------------------------------
# Cell 3: Phase 1, what ARC_15 reported and what ARC_16 scored
# -----------------------------------------------------------------------------

hdr("Phase 1: motif results")

long_path <- file.path(SUM_ROOT, TISSUE, paste0("motif_results_long_", TISSUE, ".csv"))
fam_path  <- file.path(SUM_ROOT, TISSUE, paste0("motif_families_", TISSUE, ".csv"))
for (f in c(long_path, fam_path)) if (!file.exists(f)) stop("not found: ", f, "\n  run ARC_15 on ", TISSUE, " first")
ML <- unique(fread(long_path, select = c("motif_id", "motif_name", "family")))
ML[, motif_id := as.character(motif_id)]
ML[, tf_name := trimws(gsub("\\(.*\\)", "", base::sub("^MA[0-9]+\\.[0-9]+\\.", "", motif_name)))]
PARTS <- setNames(strsplit(toupper(ML$tf_name), "::", fixed = TRUE), ML$motif_id)
FAMS <- fread(fam_path)
FAMS <- FAMS[headline == TRUE]
if (!nrow(FAMS)) stop("motif_families has no headline rows; nothing was reported to check")
ok(sprintf("%s motifs in %s families; %s reported family x set rows in headline sets (%s families)",
           fmt_n(nrow(ML)), fmt_n(uniqueN(ML$family)), fmt_n(nrow(FAMS)), fmt_n(uniqueN(FAMS$family))))

# Members of a family = every TF that is a partner in a motif of that family.
members_of <- function(fam) sort(unique(unlist(PARTS[ML[family == fam, motif_id]])))

sc_path <- file.path(PA_ROOT, TISSUE, paste0("motif_scores_per_animal_", TISSUE, ".csv"))
S16 <- NULL
if (file.exists(sc_path)) {
  S16 <- fread(sc_path, select = c("motif_id", "motif_name", "family", "celltype", "sample", "score"))
  # Library names can be all digits (brain: 40872), which fread reads back as
  # integers. They are names: keep them as text, or the join to the RNA fails.
  S16[, `:=`(motif_id = as.character(motif_id), sample = as.character(sample), celltype = as.character(celltype))]
  ok(sprintf("ARC_16 scores: %d motifs (%s)", uniqueN(S16$motif_id), paste(unique(S16$motif_name), collapse = ", ")))
} else wrn(paste0("no ARC_16 scores at ", sc_path, "; question 3 is skipped"))

# The families printed in full: those ARC_16 scored, or --focus. Everything is in the tables.
FOCUS <- if (length(FOCUS_ARG)) FOCUS_ARG else if (!is.null(S16)) unique(S16$family) else head(unique(FAMS$family), 12L)
FOCUS <- intersect(FOCUS, unique(FAMS$family))
say(paste0("  printed in full: ", paste(FOCUS, collapse = ", ")))

# -----------------------------------------------------------------------------
# Cell 4: Phase 2, object, libraries, TF features
# -----------------------------------------------------------------------------

hdr("Phase 2: RNA, libraries and TF genes")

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
disp <- function(ct) unname(ifelse(ct == TOK_ADJ, "Across cell types", ifelse(ct == TOK_BULK, "Bulk (composition)",
                            ifelse(ct %in% names(LAB), LAB[ct], gsub("_", "-", ct)))))

rna <- GetAssayData(obj, assay = "RNA", layer = "counts")
if (!inherits(rna, "dgCMatrix")) rna <- as(rna, "CsparseMatrix")
rm(obj); invisible(gc(FALSE))
both <- intersect(md$cell, colnames(rna))
if (length(both) < nrow(md)) wrn(sprintf("RNA assay and metadata hold different cells; continuing on the %s in both", fmt_n(length(both))))
md <- md[cell %in% both]
rna <- rna[, md$cell, drop = FALSE]
rna_names <- rownames(rna)

md[, sample := as.character(sample)]
LIB <- unique(md[, .(sample, animal, group = cell_group)])
if (anyDuplicated(LIB$sample)) stop("a library holds cells of more than one group; this script assumes one group per library")
setorder(LIB, group, sample)
CT <- md[, .N, by = celltype][order(-N), celltype]
NC <- md[, .N, by = .(celltype, sample)]
ncell <- function(ct, s) { v <- NC[celltype == ct & sample == s, N]; if (length(v)) v else 0L }
ok(sprintf("%s genes, %s nuclei, %d libraries, %d cell types", fmt_n(nrow(rna)), fmt_n(ncol(rna)), nrow(LIB), length(CT)))

# symbol -> RNA feature: the features' own names, then the crosswalk. As ARC_15.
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

all_tf <- sort(unique(unlist(PARTS)))
TF <- data.table(tf = all_tf, feature = unname(sym2feat[all_tf]))
TF[, resolved := !is.na(feature)]
TF[, n_motifs := vapply(tf, function(x) sum(vapply(PARTS, function(p) x %in% p, logical(1))), integer(1))]
TF[, families := vapply(tf, function(x) paste(sort(unique(ML$family[vapply(PARTS[ML$motif_id], function(p) x %in% p, logical(1))])), collapse = "; "), character(1))]
TF[, repressor := tf %in% REPRESSORS]
dump_csv(TF, "tf_list")
ok(sprintf("%d TFs across the motif file; %d have an RNA feature, %d do not (kept as 'unknown')",
           nrow(TF), sum(TF$resolved), sum(!TF$resolved)))
feats <- unique(TF[resolved == TRUE, feature])
feat2tf <- setNames(TF[resolved == TRUE, tf], TF[resolved == TRUE, feature])

# -----------------------------------------------------------------------------
# Cell 5: Phase 3, counts and detection per cell type x library
# -----------------------------------------------------------------------------

hdr("Phase 3: counts and detection")

md[, col_key := paste(celltype, sample, sep = "|")]
keys <- unique(md$col_key)
G  <- sparseMatrix(i = seq_len(nrow(md)), j = match(md$col_key, keys), x = 1, dims = c(nrow(md), length(keys)))
GS <- sparseMatrix(i = seq_len(nrow(md)), j = match(md$sample, LIB$sample), x = 1, dims = c(nrow(md), nrow(LIB)))
PB <- as.matrix(rna %*% G); colnames(PB) <- keys
PBULK <- as.matrix(rna %*% GS); colnames(PBULK) <- LIB$sample

# Detection of each TF gene: share of nuclei with at least one count.
sub <- rna[feats, , drop = FALSE]
sub@x <- as.numeric(sub@x > 0)
det_frac <- function(sel) if (sum(sel)) as.numeric(Matrix::rowSums(sub[, sel, drop = FALSE])) / sum(sel) else rep(NA_real_, length(feats))
DET <- list()
for (ct in c(CT, "__ALL__")) {
  in_ct <- if (ct == "__ALL__") rep(TRUE, nrow(md)) else md$celltype == ct
  d <- data.table(feature = feats, celltype = ct, n_nuclei = sum(in_ct), detect = det_frac(in_ct))
  for (g in unique(LIB$group)) set(d, j = paste0("detect_", g), value = det_frac(in_ct & md$cell_group == g))
  DET[[ct]] <- d
}
DET <- rbindlist(DET)
rm(rna, sub, G, GS); invisible(gc(FALSE))
ok(sprintf("%d TF genes x %d cell types", length(feats), length(CT)))

# -----------------------------------------------------------------------------
# Cell 6: Phase 4, expression per library and the group test
# -----------------------------------------------------------------------------

hdr("Phase 4: expression per library, group 1 against group 2")

# counts: genes x libraries. grp: factor with levels c(group_2, group_1), so the
# coefficient is group 1 minus group 2. Returns the test table and logCPM for
# every gene (genes that fail the expression filter keep their logCPM, no test).
run_edger_rna <- function(counts, grp) {
  y0 <- edgeR::DGEList(counts = counts, group = grp)
  keep <- edgeR::filterByExpr(y0, group = grp)
  if (sum(keep) < 50) return(NULL)
  y <- y0[keep, , keep.lib.sizes = TRUE]
  y <- edgeR::calcNormFactors(y)
  des <- stats::model.matrix(~ grp)
  y <- edgeR::estimateDisp(y, des)
  fit <- edgeR::glmQLFit(y, des, robust = TRUE)
  tt <- edgeR::topTags(edgeR::glmQLFTest(fit, coef = 2), n = Inf, sort.by = "none")$table
  y0$samples$norm.factors <- y$samples$norm.factors
  list(tab = data.table(feature = rownames(tt), logFC = tt$logFC, logCPM = tt$logCPM, p = tt$PValue, fdr_genome = tt$FDR),
       lcpm = edgeR::cpm(y0, log = TRUE, prior.count = 1), n_tested = sum(keep))
}
# Every relabelling of the libraries that keeps the group sizes, as in ARC_16.
test_two <- function(v1, v2) {
  n1 <- length(v1); v <- c(v1, v2)
  d <- mean(v1) - mean(v2)
  cmb <- utils::combn(length(v), n1)
  dp <- apply(cmb, 2, function(ix) mean(v[ix]) - mean(v[-ix]))
  list(diff = d, p_exact = mean(abs(dp) >= abs(d) - 1e-12), n_relabel = ncol(cmb),
       separated = min(v1) > max(v2) || max(v1) < min(v2))
}
fmt_vals <- function(v) paste(sprintf("%.2f", v), collapse = " ")

PERLIB <- list(); TESTS <- list()
for (con in CONTRASTS[[TISSUE]]) {
  gg <- CONTRAST_GROUPS[[con]]
  libs_con <- LIB[group %in% gg]
  if (!all(gg %in% libs_con$group)) { wrn(paste0(con, ": a group has no library; skipped")); next }
  blocks <- c(as.list(CT), TOK_BULK)
  n_done <- 0L
  for (ct in blocks) {
    libs <- if (ct == TOK_BULK) libs_con else libs_con[vapply(sample, function(s) ncell(ct, s) >= MIN_CELLS, logical(1))]
    if (sum(libs$group == gg[1]) < MIN_LIBS_GROUP || sum(libs$group == gg[2]) < MIN_LIBS_GROUP) next
    X <- if (ct == TOK_BULK) PBULK[, libs$sample, drop = FALSE] else {
      m <- PB[, paste(ct, libs$sample, sep = "|"), drop = FALSE]; colnames(m) <- libs$sample; m }
    grp <- factor(libs$group, levels = c(gg[2], gg[1]))
    r <- tryCatch(run_edger_rna(X, grp), error = function(e) { wrn(sprintf("%s %s: edgeR failed (%s)", con, ct, conditionMessage(e))); NULL })
    if (is.null(r)) next
    n_done <- n_done + 1L
    l <- r$lcpm[feats, , drop = FALSE]
    PERLIB[[paste(con, ct)]] <- data.table(contrast = con, celltype = ct, feature = rep(feats, times = ncol(l)),
                                           sample = rep(colnames(l), each = length(feats)), logcpm = as.vector(l),
                                           counts = as.vector(X[feats, , drop = FALSE]))
    i1 <- which(libs$group == gg[1]); i2 <- which(libs$group == gg[2])
    ex <- lapply(seq_along(feats), function(k) test_two(l[k, i1], l[k, i2]))
    tt <- data.table(contrast = con, group_1 = gg[1], group_2 = gg[2], celltype = ct, feature = feats,
                     n_1 = length(i1), n_2 = length(i2),
                     logcpm_1 = vapply(seq_along(feats), function(k) fmt_vals(l[k, i1]), character(1)),
                     logcpm_2 = vapply(seq_along(feats), function(k) fmt_vals(l[k, i2]), character(1)),
                     libs_1 = paste(libs$sample[i1], collapse = " "), libs_2 = paste(libs$sample[i2], collapse = " "),
                     mean_logcpm = rowMeans(l), diff_logcpm = vapply(ex, function(z) z$diff, numeric(1)),
                     p_exact = vapply(ex, function(z) z$p_exact, numeric(1)),
                     separated = vapply(ex, function(z) z$separated, logical(1)),
                     n_relabel = ex[[1]]$n_relabel, n_genes_tested = r$n_tested)
    tt <- merge(tt, r$tab, by = "feature", all.x = TRUE, sort = FALSE)
    tt[, in_filter := !is.na(p)]
    tt[, fdr_tf := NA_real_]
    tt[in_filter == TRUE, fdr_tf := stats::p.adjust(p, "BH")]
    TESTS[[paste(con, ct)]] <- tt
  }
  ok(sprintf("%s: %d cell types tested, plus bulk", con, n_done - 1L))
}
if (!length(TESTS)) stop("no cell type had enough libraries per group to test")
PERLIB <- rbindlist(PERLIB); TESTS <- rbindlist(TESTS)

# Across cell types: each library's mean logCPM over the cell types every library has.
for (con in unique(TESTS$contrast)) {
  gg <- CONTRAST_GROUPS[[con]]
  libs_con <- LIB[group %in% gg, sample]
  pc <- PERLIB[contrast == con & celltype != TOK_BULK]
  complete <- pc[, .(n = uniqueN(sample)), by = celltype][n == length(libs_con), celltype]
  if (length(complete) < 2L) { wrn(paste0(con, ": fewer than two cell types in every library; no across-cell-types row")); next }
  adj <- pc[celltype %in% complete, .(logcpm = mean(logcpm), counts = sum(counts)), by = .(contrast, feature, sample)]
  adj[, celltype := TOK_ADJ]
  PERLIB <- rbind(PERLIB, adj, use.names = TRUE)
  w <- dcast(adj, feature ~ sample, value.var = "logcpm")
  s1 <- LIB[group == gg[1], sample]; s2 <- LIB[group == gg[2], sample]
  m1 <- as.matrix(w[, ..s1]); m2 <- as.matrix(w[, ..s2])
  ex <- lapply(seq_len(nrow(w)), function(k) test_two(m1[k, ], m2[k, ]))
  TESTS <- rbind(TESTS, data.table(
    contrast = con, group_1 = gg[1], group_2 = gg[2], celltype = TOK_ADJ, feature = w$feature,
    n_1 = length(s1), n_2 = length(s2),
    logcpm_1 = vapply(seq_len(nrow(w)), function(k) fmt_vals(m1[k, ]), character(1)),
    logcpm_2 = vapply(seq_len(nrow(w)), function(k) fmt_vals(m2[k, ]), character(1)),
    libs_1 = paste(s1, collapse = " "), libs_2 = paste(s2, collapse = " "),
    mean_logcpm = rowMeans(cbind(m1, m2)), diff_logcpm = vapply(ex, function(z) z$diff, numeric(1)),
    p_exact = vapply(ex, function(z) z$p_exact, numeric(1)), separated = vapply(ex, function(z) z$separated, logical(1)),
    n_relabel = ex[[1]]$n_relabel, in_filter = FALSE), use.names = TRUE, fill = TRUE)
  ok(sprintf("%s: across-cell-types row = mean over %d cell types (%s); exact test only, no edgeR", con,
             length(complete), paste(complete, collapse = ", ")))
}

# Detection, names and the expression label.
TESTS[, det_key := fifelse(celltype %in% c(TOK_ADJ, TOK_BULK), "__ALL__", celltype)]
TESTS <- merge(TESTS, DET[, .(feature, det_key = celltype, n_nuclei, detect)], by = c("feature", "det_key"), all.x = TRUE, sort = FALSE)
DETL <- melt(DET, id.vars = c("feature", "celltype", "n_nuclei", "detect"), variable.name = "grp", value.name = "dg")
DETL[, grp := base::sub("^detect_", "", as.character(grp))]
TESTS <- merge(TESTS, DETL[, .(feature, det_key = celltype, group_1 = grp, detect_1 = dg)], by = c("feature", "det_key", "group_1"), all.x = TRUE, sort = FALSE)
TESTS <- merge(TESTS, DETL[, .(feature, det_key = celltype, group_2 = grp, detect_2 = dg)], by = c("feature", "det_key", "group_2"), all.x = TRUE, sort = FALSE)
TESTS[, det_key := NULL]
TESTS[, tf := unname(feat2tf[feature])]
TESTS[, expressed := !is.na(detect) & detect >= EXPR_MIN_PCT]
TESTS[, repressor := tf %in% REPRESSORS]
TESTS[, celltype_display := disp(celltype)]
PERLIB <- merge(PERLIB, LIB, by = "sample", sort = FALSE)
PERLIB[, tf := unname(feat2tf[feature])]
PERLIB <- merge(PERLIB, NC[, .(celltype, sample, n_cells = N)], by = c("celltype", "sample"), all.x = TRUE, sort = FALSE)

# -----------------------------------------------------------------------------
# Cell 7: Phase 5, the vendor's RNA table, if one is found
# -----------------------------------------------------------------------------

hdr("Phase 5: the vendor's RNA results for the same TFs")

VEN_OK <- FALSE
tryCatch({
  cand <- list.files(TIDY_DIR, pattern = "\\.csv$", full.names = TRUE)
  need <- c("gene", "celltype", "rna_logFC")
  hit <- cand[vapply(cand, function(f) all(need %in% tryCatch(names(suppressWarnings(fread(f, nrows = 0))), error = function(e) character(0))), logical(1))]
  if (!length(hit)) stop("no csv in ", TIDY_DIR, " has the columns ", paste(need, collapse = ", "),
                         " (found: ", paste(basename(cand), collapse = ", "), ")")
  hit <- hit[which.max(file.info(hit)$size)]
  V <- fread(hit)
  if ("tissue" %in% names(V)) V <- V[tissue == TISSUE]
  for (cl in c("rna_p_val", "rna_p_adj_loc", "contrast")) if (!cl %in% names(V)) V[, (cl) := NA]
  V[, gkey := toupper(as.character(gene))]
  key_of <- c(setNames(TF[resolved == TRUE, feature], TF[resolved == TRUE, tf]), setNames(feats, toupper(feats)))
  V[, feature := unname(key_of[gkey])]
  V <- V[!is.na(feature) & contrast %in% c(unique(TESTS$contrast), NA)]
  V <- V[order(rna_p_val)][!duplicated(paste(feature, celltype, contrast))]
  TESTS <- merge(TESTS, V[, .(feature, celltype, contrast, vendor_logFC = rna_logFC, vendor_p = rna_p_val, vendor_p_adj = rna_p_adj_loc)],
                 by = c("feature", "celltype", "contrast"), all.x = TRUE, sort = FALSE)
  TESTS[, vendor_table_suspect := celltype %in% VENDOR_SUSPECT]
  VEN_OK <- TRUE
  ok(sprintf("%s: %s TF x cell type rows matched", basename(hit), fmt_n(sum(!is.na(TESTS$vendor_logFC)))))
  cmp <- TESTS[!is.na(vendor_logFC) & !is.na(logFC) & !vendor_table_suspect]
  if (nrow(cmp) > 10) say(sprintf("  our log2FC against the vendor's, same TF and cell type: Spearman %.2f over %s rows; sign agrees in %.0f%%",
                                  stats::cor(cmp$logFC, cmp$vendor_logFC, method = "spearman"), fmt_n(nrow(cmp)),
                                  100 * mean(sign(cmp$logFC) == sign(cmp$vendor_logFC))))
  say("  (their orientation is not known: agreement far below 50% would mean their fold change is group 2 minus group 1)")
  if (length(VENDOR_SUSPECT)) say(paste0("  flagged, not compared: ", paste(VENDOR_SUSPECT, collapse = ", "), " (mislabelled tables, ARC_09)"))
}, error = function(e) wrn(paste0("vendor comparison skipped: ", conditionMessage(e))))
if (!VEN_OK) TESTS[, `:=`(vendor_logFC = NA_real_, vendor_p = NA_real_, vendor_p_adj = NA_real_, vendor_table_suspect = NA)]

setcolorder(TESTS, c("contrast", "celltype", "celltype_display", "tf", "feature", "expressed", "detect", "detect_1", "detect_2",
                     "logFC", "p", "fdr_tf", "fdr_genome", "p_exact", "separated"))
setorder(TESTS, contrast, celltype, p, na.last = TRUE)
dump_csv(TESTS, "tf_expression_tests")
setcolorder(PERLIB, c("contrast", "celltype", "tf", "feature", "sample", "animal", "group", "n_cells", "counts", "logcpm"))
dump_csv(PERLIB, "tf_expression_per_animal")

# -----------------------------------------------------------------------------
# Cell 8: Phase 6, question 3: TF expression against the motif score, per animal
# -----------------------------------------------------------------------------

hdr("Phase 6: TF expression against motif score, library by library")

LINK <- data.table()
if (!is.null(S16)) {
  rows <- list()
  for (mid in unique(S16$motif_id)) {
    fam <- S16[motif_id == mid, family][1]; mname <- S16[motif_id == mid, motif_name][1]
    tfs <- union(PARTS[[mid]], if (fam %in% ML$family) members_of(fam) else character(0))
    tfs <- intersect(tfs, TF[resolved == TRUE, tf])
    for (x in tfs) for (ct in intersect(unique(S16[motif_id == mid, celltype]), unique(PERLIB$celltype))) {
      a <- S16[motif_id == mid & celltype == ct, .(sample = as.character(sample), score)]
      b <- unique(PERLIB[tf == x & celltype == ct, .(sample = as.character(sample), logcpm)])
      d <- merge(a, b, by = "sample")
      if (nrow(d) < MIN_LINK_LIBS || stats::sd(d$logcpm) == 0 || stats::sd(d$score) == 0) next
      sp <- suppressWarnings(stats::cor.test(d$logcpm, d$score, method = "spearman"))
      d <- d[order(sample)]
      rows[[length(rows) + 1L]] <- data.table(family = fam, motif_name = mname, motif_id = mid, tf = x, celltype = ct,
                                              n_libs = nrow(d), spearman = unname(sp$estimate), p_spearman = sp$p.value,
                                              pearson = stats::cor(d$logcpm, d$score),
                                              libs = paste(d$sample, collapse = " "),
                                              tf_logcpm = fmt_vals(d$logcpm), motif_score = paste(sprintf("%+.3f", d$score), collapse = " "))
    }
  }
  LINK <- rbindlist(rows)
  if (nrow(LINK)) {
    ex <- TESTS[, .(tf, celltype, expressed, detect)]
    ex <- ex[!duplicated(paste(tf, celltype))]
    LINK <- merge(LINK, ex, by = c("tf", "celltype"), all.x = TRUE, sort = FALSE)
    LINK[, repressor := tf %in% REPRESSORS]
    LINK[, celltype_display := disp(celltype)]
    setorder(LINK, family, celltype, -spearman)
    dump_csv(LINK, "tf_motif_link")
    say(sprintf("  %s TF x motif x cell type correlations; %s with |rho| of 0.74 or more (p < 0.05 at 8 libraries); about %.0f expected by chance",
                fmt_n(nrow(LINK)), fmt_n(sum(abs(LINK$spearman) >= 0.74, na.rm = TRUE)), 0.05 * nrow(LINK)))
  } else wrn("no TF and motif score could be paired")
}

# -----------------------------------------------------------------------------
# Cell 9: Phase 7, the family check: one row per reported family x set
# -----------------------------------------------------------------------------

hdr("Phase 7: the check, family by family")

chk <- list()
for (i in seq_len(nrow(FAMS))) {
  f <- FAMS[i]
  mem <- members_of(f$family)
  tt <- TESTS[contrast == f$contrast & celltype == f$celltype & tf %in% mem]
  want <- if (f$direction == "up") 1 else -1
  tt[, expect_sign := fifelse(repressor, -want, want)]
  # The across-cell-types row has no edgeR test; its exact p and logCPM difference stand in.
  tt[, eff := fifelse(is.na(logFC), diff_logcpm, logFC)]
  tt[, pp := fifelse(celltype == TOK_ADJ, p_exact, p)]
  # Only EXPRESSED members count toward the verdict. A member below the detection
  # cut-off can reach p < 0.05 on a handful of counts and would label the family.
  tt[, differs := expressed & !is.na(pp) & pp < P_SHOW]
  tt[, supports := differs & sign(eff) == expect_sign]
  tt[, opposes := differs & sign(eff) == -expect_sign]
  e <- tt[expressed == TRUE][order(-detect)]
  lk <- if (nrow(LINK)) LINK[family == f$family & celltype == f$celltype & tf %in% e$tf] else data.table()
  chk[[i]] <- data.table(
    set_id = f$set_id, family = f$family, celltype = f$celltype, celltype_display = disp(f$celltype), contrast = f$contrast,
    direction = f$direction, regions = if (f$direction == "up") "more euchromatic in group 1" else "more heterochromatic in group 1",
    both_directions = isTRUE(f$both_directions), n_motifs_reported = f$n_motifs, best_motif = f$best_motif,
    n_members = length(mem), n_with_gene = sum(mem %in% TF[resolved == TRUE, tf]), n_in_test = nrow(tt),
    n_expressed = nrow(e), minimum_met = nrow(e) > 0L,
    expressed_members = paste(sprintf("%s (%.0f%%)", e$tf, 100 * e$detect), collapse = ", "),
    n_differ = sum(tt$differs), n_support = sum(tt$supports), n_oppose = sum(tt$opposes),
    supporting = paste(sprintf("%s (log2FC %+.2f, p %.3g)", tt[supports == TRUE, tf], tt[supports == TRUE, eff], tt[supports == TRUE, pp]), collapse = ", "),
    opposing = paste(sprintf("%s (log2FC %+.2f, p %.3g)", tt[opposes == TRUE, tf], tt[opposes == TRUE, eff], tt[opposes == TRUE, pp]), collapse = ", "),
    min_fdr_tf = if (any(!is.na(tt$fdr_tf))) min(tt$fdr_tf, na.rm = TRUE) else NA_real_,
    best_link_tf = if (nrow(lk)) lk[which.max(abs(spearman)), tf] else NA_character_,
    best_link_rho = if (nrow(lk)) lk[which.max(abs(spearman)), spearman] else NA_real_,
    tested = nrow(tt) > 0L)
}
CHK <- rbindlist(chk)
CHK[, verdict := fifelse(!tested, "cell type not testable",
                  fifelse(!minimum_met, "NO member expressed",
                  fifelse(n_support > 0L & n_oppose == 0L, "expressed; a member differs in the expected direction",
                  fifelse(n_oppose > 0L & n_support == 0L, "expressed; a member differs in the OPPOSITE direction",
                  fifelse(n_support > 0L & n_oppose > 0L, "expressed; members differ both ways", "expressed; no member differs")))))]
setorder(CHK, family, celltype, direction)
dump_csv(CHK, "tf_family_check")

subh("question 1: is at least one member of each reported family expressed where it was reported?")
tv <- CHK[tested == TRUE]
say(sprintf("  %d reported family x set rows in testable cell types: %d have an expressed member, %d do not",
            nrow(tv), sum(tv$minimum_met), sum(!tv$minimum_met)))
nm <- tv[minimum_met == FALSE]
if (nrow(nm)) {
  say("  no member detected in 10% of nuclei (a detection limit is possible; see 'detect' in tf_expression_tests):")
  for (i in seq_len(min(nrow(nm), 25L))) say(sprintf("    %-26s %-24s %-4s  %d members, %d with a gene", substr(nm$family[i], 1, 26),
                                                     substr(nm$celltype_display[i], 1, 24), nm$direction[i], nm$n_members[i], nm$n_with_gene[i]))
  if (nrow(nm) > 25L) say(sprintf("    ... and %d more, in tf_family_check", nrow(nm) - 25L))
}

subh("question 2: do the TFs differ between the groups?")
tr <- TESTS[in_filter == TRUE & !(celltype %in% c(TOK_BULK))]
say(sprintf("  %s TF x cell type tests: %s at p < %.2f (%.1f%%; chance gives 5%%), %s at FDR < 0.05 across TFs, %s at FDR < 0.05 across all genes",
            fmt_n(nrow(tr)), fmt_n(sum(tr$p < P_SHOW)), P_SHOW, 100 * mean(tr$p < P_SHOW), fmt_n(sum(tr$fdr_tf < 0.05)),
            fmt_n(sum(tr$fdr_genome < 0.05))))
say(sprintf("  family check: %d rows with a member differing in the expected direction, %d in the opposite direction",
            sum(tv$n_support > 0L), sum(tv$n_oppose > 0L)))
say("  A TF at p < 0.05 here has the same standing as an ATAC peak at p < 0.05: a candidate, not a finding.")

subh("the families printed in full")
say("  One block per family and set. 'regions' is where the motif was enriched, group 1 relative to group 2.")
say(sprintf("  Members: detection, then group 1 minus group 2 log2FC, p (edgeR, libraries), exact p; '*' = p < %.2f.", P_SHOW))
for (fam in FOCUS) {
  cf <- CHK[family == fam]
  for (i in seq_len(nrow(cf))) {
    r <- cf[i]
    say("")
    say(sprintf("  %s | %s | %s%s", r$family, r$celltype_display, r$regions, if (r$both_directions) "  [family reported in both directions]" else ""))
    say(sprintf("    verdict: %s", r$verdict))
    if (!r$tested) next
    tt <- TESTS[contrast == r$contrast & celltype == r$celltype & tf %in% members_of(fam)][order(-detect)]
    shown <- head(tt[expressed == TRUE], 12L)
    if (!nrow(shown)) { say(sprintf("    most detected member: %s at %.1f%%", tt$tf[1], 100 * tt$detect[1])); next }
    for (k in seq_len(nrow(shown))) {
      s <- shown[k]
      lk <- if (nrow(LINK)) LINK[family == fam & celltype == r$celltype & tf == s$tf] else data.table()
      say(sprintf("    %-9s %3.0f%%  log2FC %s  p %s  exact %s  %s%s%s", s$tf, 100 * s$detect,
                  if (is.na(s$logFC)) sprintf("%+.2f~", s$diff_logcpm) else sprintf("%+.2f ", s$logFC),
                  if (is.na(s$p)) "  -  " else if (s$p < 0.001) "<.001" else sprintf("%.3f", s$p), sprintf("%.3f", s$p_exact),
                  if (!is.na(s$p) && s$p < P_SHOW) "*" else " ",
                  if (nrow(lk)) sprintf("  rho with motif score %+.2f", lk$spearman[1]) else "",
                  if (isTRUE(s$repressor)) "  [repressor at this motif]" else ""))
    }
    if (nrow(tt[expressed == TRUE]) > 12L) say(sprintf("    ... %d more expressed members in tf_expression_tests", nrow(tt[expressed == TRUE]) - 12L))
    ne <- tt[expressed == FALSE]
    if (nrow(ne)) say(sprintf("    not expressed (%d): %s", nrow(ne), paste(head(sprintf("%s %.0f%%", ne$tf, 100 * ne$detect), 10L), collapse = ", ")))
    ng <- setdiff(members_of(fam), TF[resolved == TRUE, tf])
    if (length(ng)) say(sprintf("    no gene name in this genome (%d): %s", length(ng), paste(head(ng, 10L), collapse = ", ")))
  }
}
say("")
say("  '~' after a log2FC: the gene did not pass the expression filter (or this is the across-cell-types")
say("  row), so the number is the difference in mean logCPM and there is no edgeR p.")

if (nrow(LINK)) {
  subh("question 3: the strongest links between a TF's expression and its motif's score")
  say("  rho = Spearman across the libraries, same cell type. Positive = libraries with more of the TF have")
  say("  more accessible motif regions. Only expressed TFs; the 15 largest |rho|. p is shown no smaller than 0.001.")
  say("  With this many correlations the largest ones arise by chance (see the count above); the ones that")
  say("  matter are those for a family in the cell type where its motif was reported, in the family blocks.")
  top <- LINK[expressed == TRUE][order(-abs(spearman))]
  for (i in seq_len(min(nrow(top), 15L))) say(sprintf("    %-18s %-9s %-22s rho %+.2f  p %.3f  (n %d)%s", substr(top$family[i], 1, 18), top$tf[i],
                                                       substr(top$celltype_display[i], 1, 22), top$spearman[i], max(top$p_spearman[i], 0.001), top$n_libs[i],
                                                       if (top$repressor[i]) "  [repressor]" else ""))
}

hdr("Done")
say(sprintf("  %d TFs with a gene, %d cell types and summaries, %s tests", sum(TF$resolved), uniqueN(TESTS$celltype), fmt_n(nrow(TESTS))))
say(sprintf("  elapsed: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
say(paste0("  output:  ", OUT_DIR))
say("")
say("  How to read it. Question 1 is the one a motif result must pass: a family with no expressed")
say("  member in the cell type is hard to defend there. Questions 2 and 3 add support when they")
say("  agree and take nothing away when they do not: TFs are often switched without a change in mRNA.")
