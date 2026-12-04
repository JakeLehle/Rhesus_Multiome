#!/usr/bin/env Rscript
# =============================================================================
# ARC_09_preflight.R  <Brain|Colon>
#
# The R half of the preflight for the DA recompute and the motif analysis.
# Normally run through ARC_09_preflight.sh, which does the shell half first and
# then calls this with an absolute path.
#
#   source /master/jlehle/anaconda3/bin/activate multiome_R
#   Rscript /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_09_preflight.R Brain
#
# READ-ONLY. Opens the object and the tidy tables, writes CSVs into
#   /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome_ANALYSIS/02_arc/09_preflight/
# and nothing else. No object is modified and nothing is recomputed for keeps.
#
# -----------------------------------------------------------------------------
# WHAT IT ANSWERS
# -----------------------------------------------------------------------------
#
#   Phase 1  packages the recompute needs (edgeR, limma, presto, ...)
#   Phase 2  the object as it actually is: metadata columns and values, the
#            celltype token against the display label, arm against the loom,
#            fragment files reachable
#   Phase 3  cells per animal x cell type x timepoint, and which cell types
#            would clear Gate C in each contrast
#   Phase 4  SECTION 6B, INFERRED. The vendor's FindMarkers thresholds read
#            back from their own DA tables: min.pct, logfc.threshold, the rule
#            that filtered the delivered rows, only.pos, tested universe
#   Phase 5  are the vendor's peaks in our consensus set, by id and by overlap
#   Phase 6  SECTION 6B, INFERRED. Which group was ident.1, and the label
#            audit: pct_1 and pct_2 in a vendor table are the fraction of cells
#            carrying the peak in each group, so recomputing those fractions
#            for every cell type in our object says both which arm was ident.1
#            and which cell type the table really belongs to
#   Phase 7  SECTION 6B, INFERRED. Which test and which data produced their
#            p-values and their avg_log2FC, by recomputing a sample of peaks
#            under each candidate and reporting which one reproduces theirs
#   Phase 8  how many JASPAR motif names resolve to a gene in the RNA assay,
#            with and without the ARC_08 crosswalk, and how many of those TFs
#            are detected in the reference cell type
#
# Everything in phases 4, 6 and 7 is an inference from numbers, because Genohub
# supplied no methods. Each answer is written with the evidence beside it, and
# "no candidate reproduces theirs" is a legitimate outcome that is reported as
# such rather than rounded to the nearest guess.
#
# Each phase is wrapped so that one failing does not cost the others.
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
TIDY_DIR      <- file.path(ANALYSIS_ROOT, "01_tidy")
OBJ_ROOT      <- file.path(ANALYSIS_ROOT, "02_arc", "04_objects")
OUT_DIR       <- file.path(ANALYSIS_ROOT, "02_arc", "09_preflight")

REF_DIR     <- "/master/jlehle/WORKING/REFS/Mmul8"
JASPAR_MEME <- file.path(REF_DIR, "jaspar_core_vertebrates.meme")
XWALK_TSV   <- file.path(REF_DIR, "ensmmug_to_symbol.tsv")

# Same table ARC_05 and ARC_06 use, cross-checked below against the loom.
ANIMAL_ARM <- c("40872" = "THC/CBD", "40874" = "THC/CBD",
                "40877" = "THC/CBD", "40878" = "THC/CBD",
                "40873" = "VEH",     "40875" = "VEH",
                "40876" = "VEH",     "40879" = "VEH")

# Contrasts per tissue, necropsy contrast first. The two groups are listed in
# the order the vendor's token names them, so "forward" below means "ident.1 was
# the first-named group".
CONTRASTS <- list(
  Brain = c("THCCBD_vs_VEH"),
  Colon = c("VEH_vs_THCCBD", "VEH_vs_Pre", "THCCBD_vs_Pre")
)
CONTRAST_GROUPS <- list(
  THCCBD_vs_VEH = c("THCCBD", "VEH"),
  VEH_vs_THCCBD = c("VEH", "THCCBD"),
  VEH_vs_Pre    = c("VEH", "Pre"),
  THCCBD_vs_Pre = c("THCCBD", "Pre")
)

# Gate C, same values as ARC_06.
MIN_CELLS_PER_ANIMAL <- 10
MIN_ANIMALS_PER_ARM  <- 3

# The cell type whose vendor table is used to work out the test in Phase 7 and
# the TF detection preview in Phase 8. Tokens, as in obj$celltype.
REF_CELLTYPE <- list(Brain = "Microglia_1", Colon = "Macrophage")

# Phase 6: vendor peaks sampled per table for the pct comparison, and the
# fewest cells a group needs before its pct is worth comparing.
N_PCT_PEAKS     <- 3000
MIN_CELLS_GROUP <- 20

# Phase 7: peaks recomputed under each candidate test.
N_TEST_PEAKS <- 300

# Phase 8: detection cutoffs previewed for the TF expression filter.
TF_DETECT_CUTS <- c(0.01, 0.05, 0.10, 0.25)

SEED <- 20261114

# -----------------------------------------------------------------------------
# Cell 2: plumbing
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: ARC_09_preflight.R <Brain|Colon>")
TISSUE <- args[1]
if (!TISSUE %in% names(CONTRASTS)) stop("tissue must be Brain or Colon")

say  <- function(...) cat(paste0(..., "\n"))
hdr  <- function(x) { say(""); say(strrep("=", 76)); say(x); say(strrep("=", 76)) }
subh <- function(x) { say(""); say(paste0("--- ", x, " ---")) }
ok   <- function(x) say(paste0("  [ok]    ", x))
wrn  <- function(x) say(paste0("  [warn]  ", x))

# Collected as the run goes and written at the end as one small table, so the
# answers can be read (and sent back) without scrolling the log.
ANSWERS <- new.env(parent = emptyenv())
ANSWERS$rows <- list()
note_answer <- function(section, question, answer, basis = "") {
  ANSWERS$rows[[length(ANSWERS$rows) + 1L]] <- data.table(
    tissue = TISSUE, section = section, question = question,
    answer = as.character(answer), basis = as.character(basis))
  say(sprintf("  >> %s: %s", question, as.character(answer)))
}

for (fn in c("say", "hdr", "subh", "ok", "wrn", "note_answer", "dump_csv",
             "fmt_n", "lr_p", "safe_wilcox", "med_abs", "cmp_names")) {
  if (exists(fn, envir = baseenv(), inherits = FALSE)) {
    stop("helper '", fn, "' collides with base::", fn, ". Rename it.")
  }
}

fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dump_csv <- function(dt, name) {
  p <- file.path(OUT_DIR, name)
  fwrite(dt, p)
  say(sprintf("    wrote %s  (%s rows)", p, fmt_n(nrow(dt))))
  invisible(p)
}

t_start <- Sys.time()
set.seed(SEED)

hdr(paste0("ARC_09_preflight (R half) : ", TISSUE))
say(paste0("host:     ", Sys.info()[["nodename"]]))
say(paste0("started:  ", format(t_start, "%Y-%m-%d %H:%M:%S")))
say(paste0("out:      ", OUT_DIR))

# -----------------------------------------------------------------------------
# Cell 3: Phase 1, packages
# -----------------------------------------------------------------------------

hdr("Phase 1: packages")

for (p in c("Seurat", "SeuratObject", "Signac", "Matrix", "GenomicRanges", "data.table")) {
  say(sprintf("  %-16s %s", p, as.character(packageVersion(p))))
}
# What each optional package is for, so a miss can be judged rather than feared.
pk_need <- c(
  edgeR   = "per-animal pseudobulk DA (Layer B). REQUIRED for ARC_10",
  limma   = "blocking on animal in the across-cell-type model (Tier 1a)",
  presto  = "fast Wilcoxon for the cell-level layer (Layer A); optional, saves hours",
  future  = "parallel FindMarkers; optional",
  lmtest  = "Seurat's own LR test calls it; needed only if Layer A uses test.use = 'LR'",
  muscat  = "not needed by the plan as written; reported for completeness"
)
for (p in names(pk_need)) {
  have <- requireNamespace(p, quietly = TRUE)
  if (have) {
    ok(sprintf("%-8s %-10s %s", p, as.character(packageVersion(p)), pk_need[[p]]))
  } else {
    wrn(sprintf("%-8s NOT INSTALLED  %s", p, pk_need[[p]]))
  }
  note_answer("6A", paste0("package ", p), if (have) as.character(packageVersion(p)) else "missing")
}

# -----------------------------------------------------------------------------
# Cell 4: Phase 2, the object as it actually is
# -----------------------------------------------------------------------------

hdr("Phase 2: the object")

rds <- file.path(OBJ_ROOT, TISSUE, paste0("seurat_", TISSUE, "_rebuilt.rds"))
if (!file.exists(rds)) stop("not found: ", rds)
say(paste0("  reading ", rds))
obj <- readRDS(rds)
ok(sprintf("%s cells, %s peaks, %s genes", fmt_n(ncol(obj)),
           fmt_n(nrow(obj[["ATAC"]])), fmt_n(nrow(obj[["RNA"]]))))
note_answer("6A", "object cells / peaks / genes",
            sprintf("%d / %d / %d", ncol(obj), nrow(obj[["ATAC"]]), nrow(obj[["RNA"]])))

md <- as.data.table(obj@meta.data, keep.rownames = "cell")

subh("metadata columns")
for (cl in setdiff(names(md), "cell")) {
  v <- md[[cl]]
  u <- unique(as.character(v))
  say(sprintf("  %-22s %-10s %5d distinct   %s", cl, class(v)[1], length(u),
              if (length(u) <= 12) paste(sort(u), collapse = " | ")
              else paste0(paste(head(sort(u), 6), collapse = " | "), " | ...")))
}

need_cols <- c("sample", "animal", "timepoint", "group", "celltype", "celltype_display")
miss_cols <- setdiff(need_cols, names(md))
if (length(miss_cols)) {
  stop("the object is missing metadata column(s): ", paste(miss_cols, collapse = ", "),
       ". Every later phase depends on them.")
}

subh("celltype token against display label")
# obj$celltype is the join key against the vendor's tidy tables (ARC_00 writes
# it with norm_celltype, so it reads Microglia_1, not Microglia-1).
ct_pairs <- md[, .N, by = .(celltype, celltype_display)][order(-N)]
for (i in seq_len(nrow(ct_pairs))) {
  say(sprintf("  %-26s %-32s %7s cells", ct_pairs$celltype[i],
              ct_pairs$celltype_display[i], fmt_n(ct_pairs$N[i])))
}
if (anyDuplicated(ct_pairs$celltype) || anyDuplicated(ct_pairs$celltype_display)) {
  wrn("token and display label are not one-to-one; a join on either needs care")
} else {
  ok(sprintf("%d cell types, token and display label one-to-one", nrow(ct_pairs)))
}
dump_csv(ct_pairs, sprintf("celltype_tokens_%s.csv", TISSUE))

subh("arm, from the animal, cross-checked against the loom Stimulation")
md[, animal := as.character(animal)]
unknown_an <- setdiff(unique(md$animal), names(ANIMAL_ARM))
if (length(unknown_an)) {
  stop("animal(s) not in ANIMAL_ARM: ", paste(unknown_an, collapse = ", "))
}
md[, arm_animal := unname(ANIMAL_ARM[animal])]
md[, tp := as.character(timepoint)]
chk <- md[tp != "Pre", .(stim = paste(sort(unique(as.character(group))), collapse = "/")),
          by = .(animal, arm_animal)][order(animal)]
bad_arm <- character(0)
for (i in seq_len(nrow(chk))) {
  implied <- if (grepl("THC", chk$stim[i])) "THC/CBD" else
             if (grepl("VEH", chk$stim[i])) "VEH" else NA_character_
  flag <- if (is.na(implied)) "no THC/VEH in Stimulation" else
          if (implied != chk$arm_animal[i]) "MISMATCH" else "ok"
  if (flag == "MISMATCH") bad_arm <- c(bad_arm, chk$animal[i])
  say(sprintf("  %-8s table says %-8s  loom says %-22s  %s",
              chk$animal[i], chk$arm_animal[i], chk$stim[i], flag))
}
if (length(bad_arm)) {
  stop("ANIMAL_ARM disagrees with the loom for: ", paste(bad_arm, collapse = ", "))
}
ok("ANIMAL_ARM agrees with the loom for every post-infection sample")

# The three groups every contrast is built from. A pre-infection sample has no
# treatment, so it is its own group whatever arm the animal later joined.
md[, cell_group := fifelse(tp == "Pre", "Pre",
                    fifelse(arm_animal == "THC/CBD", "THCCBD", "VEH"))]
say("")
print(md[, .N, by = .(timepoint = tp, cell_group)][order(timepoint, cell_group)])

subh("fragment files")
n_frag_ok <- 0L
frag_list <- Fragments(obj[["ATAC"]])
for (f in frag_list) {
  p <- GetFragmentData(f, "path")
  has <- file.exists(p); has_tbi <- file.exists(paste0(p, ".tbi"))
  if (has && has_tbi) n_frag_ok <- n_frag_ok + 1L else {
    wrn(sprintf("%s  file:%s  index:%s", p, has, has_tbi))
  }
}
if (n_frag_ok == length(frag_list)) ok(sprintf("%d fragment files reachable, each with its .tbi", n_frag_ok))
note_answer("6A", "fragment files reachable", sprintf("%d of %d", n_frag_ok, length(frag_list)))

counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")
if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "CsparseMatrix")
peak_names <- rownames(counts)

# -----------------------------------------------------------------------------
# DO THE COUNT COLUMNS LINE UP WITH THE METADATA ROWS
#
# Changed 2026-11-14. The first run stopped here on
#     identical(colnames(counts), md$cell) is not TRUE
# which says the two differ and nothing about how. There are three ways they can
# differ and they are not equally serious, so this now says which one it is,
# aligns by cell NAME, and carries on:
#
#   attributes only   same cells, same order; the comparison failed on a names
#                     attribute or a type. Harmless.
#   order             same cells, different order. Harmless HERE once aligned,
#                     but any code that indexes a count matrix by metadata
#                     POSITION is then reading the wrong cells. ARC_06 phases 3
#                     and 4 do exactly that (counts[idx, in_ct] with in_ct built
#                     from obj$celltype_display), so this outcome means their
#                     output has to be recomputed.
#   membership        the assay and the metadata do not hold the same cells.
#
# Everything below this block indexes matrices through md, so md and counts are
# forced into one order here and that order is asserted.
# -----------------------------------------------------------------------------
subh("do the ATAC count columns line up with the metadata rows")

cmp_names <- function(a, b) {
  a <- as.character(unname(a)); b <- as.character(unname(b))
  if (identical(a, b)) "same cells, same order" else
  if (length(a) == length(b) && !anyDuplicated(a) && setequal(a, b))
    sprintf("same cells, DIFFERENT ORDER (%s of %s at another position)",
            fmt_n(sum(a != b)), fmt_n(length(a))) else
    sprintf("DIFFERENT CELLS (%s only in the first, %s only in the second)",
            fmt_n(length(setdiff(a, b))), fmt_n(length(setdiff(b, a))))
}
meta_cells <- rownames(obj@meta.data)
say(sprintf("  %-34s %s", "colnames(obj) vs meta.data:", cmp_names(colnames(obj), meta_cells)))
say(sprintf("  %-34s %s", "ATAC counts columns vs meta.data:", cmp_names(colnames(counts), meta_cells)))
say(sprintf("  %-34s %s", "RNA assay cells vs meta.data:",
            cmp_names(tryCatch(Cells(obj[["RNA"]]), error = function(e) character(0)),
                      meta_cells)))
say(sprintf("  %-34s %s", "md$cell vs meta.data rownames:", cmp_names(md$cell, meta_cells)))

cn_raw   <- colnames(counts)
cn_plain <- as.character(unname(cn_raw))
ALIGN <- NA_character_
if (identical(cn_plain, md$cell)) {
  if (identical(cn_raw, md$cell)) {
    ALIGN <- "identical"
    ok("count columns and metadata rows are identical")
  } else {
    ALIGN <- "attributes only"
    ok("same cells in the same order; they differed only in attributes")
    say(sprintf("          colnames(counts) is %s%s, md$cell is %s",
                class(cn_raw)[1],
                if (!is.null(names(cn_raw))) " carrying a names attribute" else "",
                class(md$cell)[1]))
    say("          Nothing is misaligned. Positional indexing elsewhere is safe.")
  }
} else if (length(cn_plain) == nrow(md) && !anyDuplicated(cn_plain) &&
           setequal(cn_plain, md$cell)) {
  ALIGN <- "order"
  first_diff <- which(cn_plain != md$cell)[1]
  wrn(sprintf("same %s cells but in a DIFFERENT ORDER; %s sit at another position",
              fmt_n(nrow(md)), fmt_n(sum(cn_plain != md$cell))))
  say(sprintf("          first difference at position %s: counts has %s, metadata has %s",
              fmt_n(first_diff), cn_plain[first_diff], md$cell[first_diff]))
  say("          Aligned by cell name for this run, so the phases below are correct.")
  say("")
  wrn("THIS MATTERS OUTSIDE THIS SCRIPT. ARC_06 phases 3 and 4 subset the count")
  say("          matrix by metadata position (counts[idx, in_ct]). With the two in")
  say("          different orders those phases summed the wrong cells, so")
  say("          peak_support_<tissue>.csv and da_pseudobulk_<tissue>.csv need to be")
  say("          recomputed with name-based indexing before anything is quoted")
  say("          from them. ARC_05 indexes by name and is not affected.")
  counts <- counts[, match(md$cell, cn_plain), drop = FALSE]
} else {
  ALIGN <- "membership"
  only_assay <- setdiff(cn_plain, md$cell); only_meta <- setdiff(md$cell, cn_plain)
  wrn(sprintf("the ATAC assay and the metadata do not hold the same cells: %s only in the assay, %s only in the metadata",
              fmt_n(length(only_assay)), fmt_n(length(only_meta))))
  if (length(only_assay)) say(sprintf("          assay only, e.g. %s", paste(head(only_assay, 3), collapse = ", ")))
  if (length(only_meta))  say(sprintf("          metadata only, e.g. %s", paste(head(only_meta, 3), collapse = ", ")))
  if (anyDuplicated(cn_plain)) wrn(sprintf("%s duplicated column name(s) in the count matrix",
                                           fmt_n(sum(duplicated(cn_plain)))))
  keep_cells <- md$cell[md$cell %in% cn_plain]
  if (!length(keep_cells)) stop("no cell name is shared between the ATAC assay and the metadata")
  md <- md[cell %in% keep_cells]
  counts <- counts[, match(md$cell, cn_plain), drop = FALSE]
  say(sprintf("          continuing on the %s cells present in both", fmt_n(nrow(md))))
}
colnames(counts) <- md$cell
if (!identical(colnames(counts), md$cell)) {
  stop("count columns still do not match the metadata after aligning by name")
}
ok(sprintf("counts and metadata now share one order over %s cells", fmt_n(nrow(md))))
note_answer("6A", "ATAC count columns against metadata rows", ALIGN,
            "identical or attributes only is harmless; order means ARC_06 phases 3-4 need recomputing")

# -----------------------------------------------------------------------------
# Cell 5: Phase 3, cells per animal and the Gate C projection
# -----------------------------------------------------------------------------

hdr("Phase 3: cells per animal x cell type x timepoint, and Gate C")

tryCatch({
  cpa <- md[, .N, by = .(celltype, celltype_display, animal, arm = arm_animal,
                         timepoint = tp, cell_group)]
  setnames(cpa, "N", "n_cells")
  setorder(cpa, celltype, cell_group, animal)
  dump_csv(cpa, sprintf("cells_per_animal_%s.csv", TISSUE))

  gate_rows <- list()
  for (con in CONTRASTS[[TISSUE]]) {
    gg <- CONTRAST_GROUPS[[con]]
    for (ctk in ct_pairs$celltype) {
      x <- cpa[celltype == ctk]
      n1 <- x[cell_group == gg[1]]; n2 <- x[cell_group == gg[2]]
      a1 <- sum(n1$n_cells >= MIN_CELLS_PER_ANIMAL)
      a2 <- sum(n2$n_cells >= MIN_CELLS_PER_ANIMAL)
      gate_rows[[length(gate_rows) + 1L]] <- data.table(
        tissue = TISSUE, contrast = con, celltype = ctk,
        celltype_display = ct_pairs[celltype == ctk, celltype_display][1],
        group_1 = gg[1], group_2 = gg[2],
        cells_1 = sum(n1$n_cells), cells_2 = sum(n2$n_cells),
        animals_1 = nrow(n1), animals_2 = nrow(n2),
        animals_1_over_floor = a1, animals_2_over_floor = a2,
        per_animal_1 = paste(sprintf("%s:%d", n1$animal, n1$n_cells), collapse = " "),
        per_animal_2 = paste(sprintf("%s:%d", n2$animal, n2$n_cells), collapse = " "),
        shared_animals = length(intersect(n1$animal, n2$animal)),
        gate_c = a1 >= MIN_ANIMALS_PER_ARM & a2 >= MIN_ANIMALS_PER_ARM)
    }
  }
  gate <- rbindlist(gate_rows)
  dump_csv(gate, sprintf("gate_c_projection_%s.csv", TISSUE))

  for (con in CONTRASTS[[TISSUE]]) {
    g <- gate[contrast == con][order(-gate_c, -(cells_1 + cells_2))]
    subh(sprintf("%s  (need %d cells per animal, %d animals per group)",
                 con, MIN_CELLS_PER_ANIMAL, MIN_ANIMALS_PER_ARM))
    say(sprintf("  %-30s %8s %8s  %-9s %s", "cell type",
                paste0("n ", g$group_1[1]), paste0("n ", g$group_2[1]), "animals", "Gate C"))
    for (i in seq_len(nrow(g))) {
      say(sprintf("  %-30s %8s %8s  %d and %d   %s", g$celltype_display[i],
                  fmt_n(g$cells_1[i]), fmt_n(g$cells_2[i]),
                  g$animals_1_over_floor[i], g$animals_2_over_floor[i],
                  if (g$gate_c[i]) "pass" else "FAIL"))
    }
    note_answer("6A", paste0("cell types clearing Gate C, ", con),
                sprintf("%d of %d", sum(g$gate_c), nrow(g)),
                paste(g[gate_c == FALSE, celltype], collapse = ";"))
    if (any(g$shared_animals > 0)) {
      say(sprintf("  note: the two groups share up to %d animal(s), so this contrast is",
                  max(g$shared_animals)))
      say("        partially paired. An unpaired model treats those as independent.")
    }
  }
}, error = function(e) wrn(paste0("Phase 3 failed: ", conditionMessage(e))))

# -----------------------------------------------------------------------------
# Cell 6: Phase 4, the vendor's thresholds read back from their own tables
#
# FindMarkers drops a peak unless it is detected in at least min.pct of cells in
# EITHER group, and unless |avg_log2FC| reaches logfc.threshold. So across a
# delivered table:
#
#   the smallest value of max(pct_1, pct_2)   sits just above min.pct
#   the smallest |avg_log2FC|                 sits just above logfc.threshold
#   the largest p_val (or p_val_adj)          shows whether rows were then
#                                             filtered on significance
#   p_val_adj / p_val                         is the Bonferroni denominator,
#                                             which is the number of features
#                                             in the assay, not the number tested
# -----------------------------------------------------------------------------

hdr("Phase 4 (6B, inferred): the vendor's FindMarkers thresholds")

da_t <- NULL
tryCatch({
  da_path <- file.path(TIDY_DIR, "peaks_da.csv")
  if (!file.exists(da_path)) stop("not found: ", da_path)
  da <- fread(da_path)
  da_t <- da[tissue == TISSUE]
  rm(da)
  if (!nrow(da_t)) stop("peaks_da.csv has no rows for ", TISSUE)
  ok(sprintf("%s vendor DA rows for %s, %d cell types, contrasts: %s",
             fmt_n(nrow(da_t)), TISSUE, uniqueN(da_t$celltype),
             paste(sort(unique(da_t$contrast)), collapse = ", ")))

  vt_not_in_obj <- setdiff(unique(da_t$celltype), ct_pairs$celltype)
  if (length(vt_not_in_obj)) {
    wrn(paste0("vendor cell type token(s) with no match in obj$celltype: ",
               paste(vt_not_in_obj, collapse = ", ")))
  } else ok("every vendor cell type token is present in obj$celltype")
  no_da <- setdiff(ct_pairs$celltype, unique(da_t$celltype))
  if (length(no_da)) {
    say(sprintf("  object cell types the vendor never tested for DA: %s",
                paste(no_da, collapse = ", ")))
  }

  vs <- da_t[, {
    mx <- pmax(pct_1, pct_2, na.rm = TRUE)
    r  <- atac_p_val_adj / atac_p_val
    r  <- r[which(is.finite(r) & atac_p_val_adj < 0.9 & atac_p_val > 0)]
    .(n_rows = .N,
      min_of_max_pct = min(mx, na.rm = TRUE),
      min_of_min_pct = min(pmin(pct_1, pct_2, na.rm = TRUE), na.rm = TRUE),
      min_abs_log2FC = min(abs(atac_log2FC), na.rm = TRUE),
      max_p_val      = max(atac_p_val, na.rm = TRUE),
      max_p_val_adj  = max(atac_p_val_adj, na.rm = TRUE),
      n_p_adj_lt_05  = sum(atac_p_val_adj < 0.05, na.rm = TRUE),
      frac_positive  = mean(atac_log2FC > 0, na.rm = TRUE),
      n_tests_est    = if (length(r)) round(stats::median(r)) else NA_real_)
  }, by = .(contrast, celltype)][order(contrast, celltype)]
  print(vs)
  dump_csv(vs, sprintf("vendor_da_settings_%s.csv", TISSUE))

  subh("what those numbers imply")
  mp <- min(vs$min_of_max_pct)
  note_answer("6B", "min.pct (inferred)",
              sprintf("at or just below %.4f", mp),
              sprintf("smallest max(pct_1, pct_2) in any table; per-table range %.4f to %.4f",
                      min(vs$min_of_max_pct), max(vs$min_of_max_pct)))
  say("     Seurat defaults are 0.1 (v4) and 0.01 (v5); 0.05 is common in Signac vignettes.")

  ml <- min(vs$min_abs_log2FC)
  note_answer("6B", "logfc.threshold (inferred)",
              sprintf("at or just below %.4f", ml),
              sprintf("smallest |avg_log2FC| in any table; per-table range %.4f to %.4f",
                      min(vs$min_abs_log2FC), max(vs$min_abs_log2FC)))
  say("     Seurat defaults are 0.25 (v4) and 0.1 (v5).")

  mxp <- max(vs$max_p_val); mxa <- max(vs$max_p_val_adj)
  filt <- if (mxa <= 0.05 + 1e-12) "rows filtered to p_val_adj < 0.05" else
          if (mxp <= 0.05 + 1e-12) "rows filtered to p_val < 0.05" else
          if (mxp <= 0.01 + 1e-12) "rows filtered to p_val < 0.01" else
          sprintf("no significance filter visible (largest p_val %.3g)", mxp)
  note_answer("6B", "rule that filtered the delivered rows (inferred)", filt,
              sprintf("largest p_val %.4g, largest p_val_adj %.4g across tables", mxp, mxa))

  op <- if (all(vs$frac_positive == 1)) "TRUE (every row positive)" else
        if (all(vs$frac_positive == 0)) "every row NEGATIVE, check orientation" else
        sprintf("FALSE (positive fraction %.2f to %.2f)",
                min(vs$frac_positive), max(vs$frac_positive))
  note_answer("6B", "only.pos (inferred)", op)

  nt <- vs$n_tests_est[!is.na(vs$n_tests_est)]
  if (length(nt)) {
    note_answer("6B", "Bonferroni denominator, their peak universe (inferred)",
                sprintf("%s (range %s to %s)", fmt_n(stats::median(nt)),
                        fmt_n(min(nt)), fmt_n(max(nt))),
                sprintf("ours is %s consensus peaks", fmt_n(length(peak_names))))
  }
}, error = function(e) wrn(paste0("Phase 4 failed: ", conditionMessage(e))))

# -----------------------------------------------------------------------------
# Cell 7: Phase 5, the vendor's peaks against our consensus set
# -----------------------------------------------------------------------------

hdr("Phase 5: are the vendor's peaks in our consensus set")

pk_parts <- tstrsplit(peak_names, "-", fixed = TRUE)
pk_gr <- GRanges(pk_parts[[1]], IRanges(as.integer(pk_parts[[2]]), as.integer(pk_parts[[3]])))
rm(pk_parts)

vmap <- NULL   # vendor peak_id -> row index in our peak matrix
tryCatch({
  if (is.null(da_t)) stop("no vendor DA table loaded")
  vp <- unique(da_t[, .(peak_id, chrom, start, end)])
  say(sprintf("  vendor DA peaks (distinct):     %s", fmt_n(nrow(vp))))

  # WHICH COORDINATE CONVENTION ARE THEIR IDS IN
  #
  # Changed 2026-11-15. The first full run matched 1.47% of vendor ids as
  # written and 80.22% once the start was shifted by +1. Our ids come from
  # ARC_04, which converts each BED start to 1-based (start + 1). The vendor's
  # ids carry the BED start as it is, 0-based. So four in five of "their" peaks
  # are our peaks under another convention, and the earlier verdict that their
  # set was "not the same merge" was wrong.
  #
  # The convention is measured here, not assumed: whichever shift matches the
  # most ids wins, and a peak that matches under it is the SAME peak, so its
  # counts should be the vendor's counts. Everything below uses that.
  shifts <- c(0L, 1L, -1L)
  m_by_shift <- lapply(shifts, function(sh)
    match(paste0(vp$chrom, "-", vp$start + sh, "-", vp$end), peak_names))
  frac_by_shift <- vapply(m_by_shift, function(m) mean(!is.na(m)), numeric(1))
  for (k in seq_along(shifts)) {
    say(sprintf("  id match with vendor start %+d:    %s  (%.2f%%)", shifts[k],
                fmt_n(sum(!is.na(m_by_shift[[k]]))), 100 * frac_by_shift[k]))
  }
  best_shift <- which.max(frac_by_shift)
  START_SHIFT <- shifts[best_shift]
  vp[, same := m_by_shift[[best_shift]]]
  n_same <- sum(!is.na(vp$same))
  if (START_SHIFT == 0L) {
    ok("vendor ids and ours use the same coordinate convention")
  } else {
    ok(sprintf("vendor start %+d reproduces our ids: theirs are %s-based starts, ours are %s-based",
               START_SHIFT, if (START_SHIFT == 1L) "0" else "2", "1"))
    say(sprintf("          our peak chrN-S-E is their chrN-%s-E",
                if (START_SHIFT == 1L) "(S-1)" else "(S+1)"))
  }

  # Overlap is computed in OUR convention.
  vgr <- GRanges(vp$chrom, IRanges(vp$start + START_SHIFT, vp$end))
  hit <- findOverlaps(vgr, pk_gr, select = "first")
  vp[, overlap := hit]
  say(sprintf("  overlap any of our peaks:       %s  (%.2f%%)",
              fmt_n(sum(!is.na(hit))), 100 * mean(!is.na(hit))))
  n_multi <- sum(countOverlaps(vgr, pk_gr) > 1)
  say(sprintf("  overlap MORE than one of ours:  %s  (%.2f%%)",
              fmt_n(n_multi), 100 * n_multi / nrow(vp)))
  vp[, idx := fifelse(!is.na(same), same, overlap)]
  vp[, how := fifelse(!is.na(same), "same", fifelse(!is.na(overlap), "overlap", "none"))]
  vp[!is.na(idx), our_width := width(pk_gr)[idx]]
  vp[, vendor_width := end - (start + START_SHIFT) + 1L]
  say("")
  say("  width of vendor peak against the peak of ours it maps to:")
  print(vp[!is.na(idx), .(n = .N,
                          median_vendor = as.numeric(stats::median(vendor_width)),
                          median_ours   = as.numeric(stats::median(our_width)),
                          frac_same_width = mean(vendor_width == our_width)), by = how])
  vmap <- vp[, .(peak_id, idx, how)]
  dump_csv(vp[, .(peak_id, chrom, start, end, how,
                  our_peak = fifelse(is.na(idx), NA_character_, peak_names[idx]),
                  vendor_width, our_width)],
           sprintf("peak_crosswalk_%s.csv", TISSUE))
  note_answer("6B", "vendor peak id convention (measured)",
              if (START_SHIFT == 0L) "same as ours" else
                sprintf("vendor start %+d equals ours; their ids keep the 0-based BED start", START_SHIFT),
              sprintf("id match %.2f%% as written, %.2f%% under the best shift",
                      100 * frac_by_shift[1], 100 * frac_by_shift[best_shift]))
  note_answer("6B", "vendor DA peaks found in our consensus set",
              sprintf("%.2f%% are the same peak, %.2f%% overlap one of ours",
                      100 * n_same / nrow(vp), 100 * mean(!is.na(hit))),
              "same peak means identical boundaries once the convention is applied")
  note_answer("6B", "how their peak set was built (inferred)",
              if (n_same / nrow(vp) > 0.9) "the same reduced union of per-library peaks as ours" else
              if (n_same / nrow(vp) > 0.6) "largely the same merge as ours; a minority of boundaries differ" else
                "NOT the same merge as ours; aggr or a re-call is likely",
              sprintf("%.1f%% of their peaks have boundaries identical to ours", 100 * n_same / nrow(vp)))
}, error = function(e) wrn(paste0("Phase 5 failed: ", conditionMessage(e))))

# -----------------------------------------------------------------------------
# Cell 8: Phase 6, which group was ident.1, and the label audit
#
# pct_1 and pct_2 are slot-independent: they are simply the fraction of cells in
# each group with a non-zero count for the peak. So for one vendor table we can
# compute that fraction for every cell type in our object, in each group, and
# ask two things at once:
#
#   which CELL TYPE reproduces the table      the label audit. The RNA tables
#                                             for Oligodendrocytes and
#                                             Interneuron hold another cell
#                                             type's numbers; this says whether
#                                             the DA tables have the same defect
#   in which ORIENTATION                      forward means ident.1 was the
#                                             first-named group of the contrast
#
# The error is the median over sampled peaks of the mean absolute difference in
# the two percentages. Seurat rounds pct to 3 decimals, so a true match sits at
# roughly 0.001 or below when the peak ids are identical.
# -----------------------------------------------------------------------------

hdr("Phase 6 (6B, inferred): ident.1 and the label audit")

orient <- list()   # contrast|token -> list(ident1, ident2, forward)
tryCatch({
  if (is.null(da_t) || is.null(vmap)) stop("needs the vendor table and the crosswalk")
  cellgrp <- md$cell_group
  ct_tok  <- as.character(md$celltype)
  lab_of  <- setNames(ct_pairs$celltype_display, ct_pairs$celltype)
  audit_rows <- list(); verdict_rows <- list()

  for (con in intersect(CONTRASTS[[TISSUE]], unique(da_t$contrast))) {
    gg <- CONTRAST_GROUPS[[con]]
    dc <- merge(da_t[contrast == con, .(celltype, peak_id, pct_1, pct_2)],
                vmap, by = "peak_id")
    dc <- dc[!is.na(idx) & !is.na(pct_1) & !is.na(pct_2)]
    if (!nrow(dc)) { wrn(paste0(con, ": no vendor peaks map onto ours")); next }
    # Prefer peaks that are the SAME peak in both sets, where the counts should
    # be identical. Overlap-mapped peaks are the fallback.
    dc <- dc[, {
      ex <- which(how == "same")
      pool <- if (length(ex) >= 200L) ex else seq_len(.N)
      .SD[pool[sample.int(length(pool), min(length(pool), N_PCT_PEAKS))]]
    }, by = celltype]

    U <- sort(unique(dc$idx))
    B <- counts[U, , drop = FALSE]
    B@x <- as.numeric(B@x > 0)

    pct_tab <- list()
    for (ctk in ct_pairs$celltype) {
      i1 <- which(ct_tok == ctk & cellgrp == gg[1])
      i2 <- which(ct_tok == ctk & cellgrp == gg[2])
      if (length(i1) < MIN_CELLS_GROUP || length(i2) < MIN_CELLS_GROUP) next
      pct_tab[[ctk]] <- list(
        p1 = Matrix::rowSums(B[, i1, drop = FALSE]) / length(i1),
        p2 = Matrix::rowSums(B[, i2, drop = FALSE]) / length(i2),
        n1 = length(i1), n2 = length(i2))
    }
    rm(B)

    subh(sprintf("%s   (forward = ident.1 was %s)", con, gg[1]))
    say(sprintf("  %-24s %-26s %9s %9s  %-8s %s", "vendor table", "best-matching cell type",
                "err best", "err own", "ident.1", "verdict"))
    for (vt in sort(unique(dc$celltype))) {
      r <- dc[celltype == vt]
      pos <- match(r$idx, U)
      res <- rbindlist(lapply(names(pct_tab), function(ctk) {
        pt <- pct_tab[[ctk]]
        data.table(
          contrast = con, vendor_table = vt, object_celltype = ctk,
          n_peaks = nrow(r), frac_exact = mean(r$how == "same"),
          err_forward = stats::median((abs(r$pct_1 - pt$p1[pos]) + abs(r$pct_2 - pt$p2[pos])) / 2),
          err_reverse = stats::median((abs(r$pct_1 - pt$p2[pos]) + abs(r$pct_2 - pt$p1[pos])) / 2))
      }))
      if (!nrow(res)) next
      res[, err_best := pmin(err_forward, err_reverse)]
      audit_rows[[length(audit_rows) + 1L]] <- res
      b <- res[which.min(err_best)]
      own <- res[object_celltype == vt]
      fwd <- b$err_forward <= b$err_reverse
      id1 <- if (fwd) gg[1] else gg[2]
      # Is the winner clearly separated from the runner-up, or a coin flip?
      second <- sort(res$err_best)[min(2L, nrow(res))]
      decisive <- nrow(res) == 1L || b$err_best < 0.5 * second
      verdict <- if (b$object_celltype == vt && decisive) "label ok" else
                 if (b$object_celltype == vt) "label ok, weakly separated" else
                 if (!nrow(own)) sprintf("own type has under %d cells per group; best is %s",
                                         MIN_CELLS_GROUP, b$object_celltype) else
                 sprintf("MISLABELLED? matches %s", b$object_celltype)
      say(sprintf("  %-24s %-26s %9.4f %9s  %-8s %s", vt, b$object_celltype, b$err_best,
                  if (nrow(own)) sprintf("%.4f", own$err_best) else "n/a", id1, verdict))
      verdict_rows[[length(verdict_rows) + 1L]] <- data.table(
        tissue = TISSUE, contrast = con, vendor_table = vt,
        vendor_label = unname(lab_of[vt]),
        best_object_celltype = b$object_celltype, err_best = b$err_best,
        err_own_celltype = if (nrow(own)) own$err_best else NA_real_,
        err_runner_up = second, decisive = decisive,
        ident_1 = id1, ident_2 = setdiff(gg, id1), forward = fwd,
        n_peaks = b$n_peaks, frac_exact = b$frac_exact, verdict = verdict)
      orient[[paste(con, vt, sep = "|")]] <- list(ident1 = id1, ident2 = setdiff(gg, id1),
                                                  forward = fwd, matched = b$object_celltype)
    }
  }

  if (length(verdict_rows)) {
    verdicts <- rbindlist(verdict_rows)
    dump_csv(rbindlist(audit_rows), sprintf("label_audit_all_pairs_%s.csv", TISSUE))
    dump_csv(verdicts, sprintf("ident1_and_label_audit_%s.csv", TISSUE))
    for (con in unique(verdicts$contrast)) {
      v <- verdicts[contrast == con]
      tab <- sort(table(v$ident_1), decreasing = TRUE)
      note_answer("6B", paste0("ident.1 in ", con, " (inferred)"),
                  sprintf("%s in %d of %d tables", names(tab)[1], as.integer(tab[1]), nrow(v)),
                  sprintf("median pct error %.4f; positive atac_log2FC then means higher in %s",
                          stats::median(v$err_best), names(tab)[1]))
      if (length(tab) > 1) {
        wrn(sprintf("%s: orientation is NOT the same in every table (%s). Read the CSV.",
                    con, paste(sprintf("%s x%d", names(tab), as.integer(tab)), collapse = ", ")))
      }
      bad <- v[best_object_celltype != vendor_table]
      note_answer("6B", paste0("DA tables whose numbers match a different cell type, ", con),
                  if (nrow(bad)) paste(sprintf("%s->%s", bad$vendor_table, bad$best_object_celltype),
                                       collapse = "; ") else "none",
                  "by pct_1/pct_2 against every cell type in the object")
      if (stats::median(v$err_best) > 0.01) {
        wrn(sprintf("%s: even the best match is off by a median of %.3f in pct. The vendor's",
                    con, stats::median(v$err_best)))
        say("          cells or counts differ from ours more than rounding explains, so")
        say("          treat the orientation as indicative and check the group definition")
        say("          (for the _vs_Pre contrasts, which samples they pooled as 'Pre').")
      }
    }
  }
}, error = function(e) wrn(paste0("Phase 6 failed: ", conditionMessage(e))))

# -----------------------------------------------------------------------------
# Cell 9: Phase 7, which test and which data
#
# For a sample of the reference cell type's vendor peaks (same-peak matches only,
# so the counts should be the vendor's counts), recompute the p-value and the
# log2 fold change under each candidate and see which reproduces theirs.
#
# p-value candidates
#   wilcox_counts        Wilcoxon rank-sum on raw counts
#   wilcox_depthnorm     Wilcoxon on counts / cell depth. TF-IDF is a monotone
#                        transform of that within one peak, so this is also
#                        "Wilcoxon on the TF-IDF data slot"
#   lr_counts            logistic regression, group ~ count, LR test against null
#   lr_counts_depth      the same with cell depth as a latent variable
#   lr_tfidf             logistic regression on TF-IDF values
#   lr_tfidf_depth       the same with depth as a latent variable, which is the
#                        setting the Signac vignettes recommend
#
# log2FC candidates (x1, x2 are the two groups; E = expm1 of the TF-IDF value)
#   signac_tfidf         log2(mean(tfidf_1) + 1) - log2(mean(tfidf_2) + 1)
#   seurat_v4_tfidf      log2(mean(E_1) + 1)     - log2(mean(E_2) + 1)
#   seurat_v5_tfidf      log2((sum(E_1) + 1)/n1) - log2((sum(E_2) + 1)/n2)
#   counts_ratio         log2(mean(counts_1) + 1) - log2(mean(counts_2) + 1)
#
# These are candidates written from the documented behaviour of those versions,
# not from the vendor's code. If none reproduces their numbers the script says
# so, and Layer A in ARC_10 is then an approximation to be labelled as one.
# -----------------------------------------------------------------------------

hdr("Phase 7 (6B, inferred): which test and which data")

lr_p <- function(y, v, latent = NULL) {
  out <- tryCatch({
    if (is.null(latent)) {
      f1 <- suppressWarnings(stats::glm(y ~ v, family = stats::binomial()))
      f0 <- suppressWarnings(stats::glm(y ~ 1, family = stats::binomial()))
    } else {
      f1 <- suppressWarnings(stats::glm(y ~ v + latent, family = stats::binomial()))
      f0 <- suppressWarnings(stats::glm(y ~ latent, family = stats::binomial()))
    }
    stats::pchisq(f0$deviance - f1$deviance, df = 1, lower.tail = FALSE)
  }, error = function(e) NA_real_)
  out
}
safe_wilcox <- function(a, b) {
  tryCatch(suppressWarnings(stats::wilcox.test(a, b)$p.value), error = function(e) NA_real_)
}
med_abs <- function(a, b) stats::median(abs(a - b), na.rm = TRUE)

tryCatch({
  if (is.null(da_t)) stop("no vendor DA table loaded")
  con <- intersect(CONTRASTS[[TISSUE]], unique(da_t$contrast))[1]
  vt  <- REF_CELLTYPE[[TISSUE]]
  key <- paste(con, vt, sep = "|")
  if (is.null(orient[[key]])) stop("Phase 6 gave no orientation for ", key)
  o <- orient[[key]]
  if (o$matched != vt) {
    wrn(sprintf("the %s table matched %s in Phase 6, so this test uses %s cells",
                vt, o$matched, o$matched))
  }
  use_ct <- o$matched
  i1 <- which(as.character(md$celltype) == use_ct & md$cell_group == o$ident1)
  i2 <- which(as.character(md$celltype) == use_ct & md$cell_group == o$ident2)
  say(sprintf("  contrast %s, cell type %s: ident.1 = %s (%s cells), ident.2 = %s (%s cells)",
              con, use_ct, o$ident1, fmt_n(length(i1)), o$ident2, fmt_n(length(i2))))

  # Vendor peaks that are the SAME peak as one of ours once the id convention
  # is applied (Phase 5). The first full run used ids that matched as written,
  # which were 24 coincidental matches and not the 900-odd real ones.
  if (is.null(vmap)) stop("Phase 5 produced no crosswalk")
  r <- merge(da_t[contrast == con & celltype == vt &
                  !is.na(atac_p_val) & !is.na(atac_log2FC)],
             vmap[how == "same", .(peak_id, idx)], by = "peak_id")
  if (nrow(r) < 20) stop("fewer than 20 same-peak vendor peaks for ", key)
  r <- r[sample.int(nrow(r), min(nrow(r), N_TEST_PEAKS))]
  ridx <- r$idx
  say(sprintf("  recomputing %d peaks under each candidate", nrow(r)))

  cells <- c(i1, i2)
  y <- c(rep(1L, length(i1)), rep(0L, length(i2)))
  depth <- if ("atac_peak_counts" %in% names(md)) as.numeric(md$atac_peak_counts) else
           as.numeric(Matrix::colSums(counts))
  dsub <- depth[cells]
  # IDF as Signac's default TF-IDF defines it: cells in the object divided by
  # the peak's total count across those cells.
  idf <- ncol(counts) / pmax(Matrix::rowSums(counts[ridx, , drop = FALSE]), 1)
  X <- as.matrix(counts[ridx, cells, drop = FALSE])
  g1 <- seq_along(i1); g2 <- length(i1) + seq_along(i2)

  cand <- rbindlist(lapply(seq_len(nrow(X)), function(k) {
    x <- as.numeric(X[k, ])
    xn <- x / dsub * 1e4                 # counts per 10k, rank-equivalent to TF-IDF
    E  <- xn * idf[k]                    # expm1 of the TF-IDF value
    tf <- log1p(E)                       # the TF-IDF value itself
    data.table(
      p_wilcox_counts    = safe_wilcox(x[g1], x[g2]),
      p_wilcox_depthnorm = safe_wilcox(xn[g1], xn[g2]),
      p_lr_counts        = lr_p(y, x),
      p_lr_counts_depth  = lr_p(y, x, dsub),
      p_lr_tfidf         = lr_p(y, tf),
      p_lr_tfidf_depth   = lr_p(y, tf, dsub),
      lfc_signac_tfidf    = log2(mean(tf[g1]) + 1) - log2(mean(tf[g2]) + 1),
      lfc_seurat_v4_tfidf = log2(mean(E[g1]) + 1) - log2(mean(E[g2]) + 1),
      lfc_seurat_v5_tfidf = log2((sum(E[g1]) + 1) / length(g1)) -
                            log2((sum(E[g2]) + 1) / length(g2)),
      lfc_counts_ratio    = log2(mean(x[g1]) + 1) - log2(mean(x[g2]) + 1),
      pct_1_ours = mean(x[g1] > 0), pct_2_ours = mean(x[g2] > 0))
  }))
  out <- cbind(r[, .(peak_id, vendor_p = atac_p_val, vendor_log2FC = atac_log2FC,
                     vendor_pct_1 = pct_1, vendor_pct_2 = pct_2)], cand)
  dump_csv(out, sprintf("test_inference_%s.csv", TISSUE))

  say(sprintf("  pct check on these peaks: median |pct_1 diff| %.4f, |pct_2 diff| %.4f",
              med_abs(out$pct_1_ours, out$vendor_pct_1),
              med_abs(out$pct_2_ours, out$vendor_pct_2)))

  lp <- function(p) log10(pmax(p, 1e-300))
  subh("p-value candidates (distance from the vendor's, in log10 units)")
  pc <- grep("^p_", names(cand), value = TRUE)
  ptab <- rbindlist(lapply(pc, function(nm) data.table(
    candidate = base::sub("^p_", "", nm),
    median_abs_log10_diff = med_abs(lp(out[[nm]]), lp(out$vendor_p)),
    spearman = suppressWarnings(stats::cor(lp(out[[nm]]), lp(out$vendor_p),
                                           method = "spearman", use = "complete.obs")),
    frac_within_0.05 = mean(abs(lp(out[[nm]]) - lp(out$vendor_p)) < 0.05, na.rm = TRUE))))
  setorder(ptab, median_abs_log10_diff)
  print(ptab)
  bp <- ptab[1]
  note_answer("6B", "test.use and data (inferred)",
              if (bp$median_abs_log10_diff < 0.05) paste0(bp$candidate, " REPRODUCES their p-values")
              else if (bp$median_abs_log10_diff < 0.5) paste0(bp$candidate, " is closest, not exact")
              else paste0("NO candidate reproduces them; closest is ", bp$candidate),
              sprintf("median |log10 p diff| %.3f, Spearman %.3f, runner-up %s at %.3f",
                      bp$median_abs_log10_diff, bp$spearman,
                      ptab$candidate[2], ptab$median_abs_log10_diff[2]))
  note_answer("6B", "latent.vars (inferred)",
              if (grepl("_depth$", bp$candidate) && bp$median_abs_log10_diff < 0.5)
                "cell depth, or something close to it" else
              if (bp$median_abs_log10_diff < 0.5) "none visible" else "undetermined",
              "from which p-value candidate fits best")

  subh("log2FC candidates (distance from the vendor's avg_log2FC)")
  lc <- grep("^lfc_", names(cand), value = TRUE)
  ltab <- rbindlist(lapply(lc, function(nm) data.table(
    candidate = base::sub("^lfc_", "", nm),
    median_abs_diff = med_abs(out[[nm]], out$vendor_log2FC),
    pearson = suppressWarnings(stats::cor(out[[nm]], out$vendor_log2FC, use = "complete.obs")),
    sign_agreement = mean(sign(out[[nm]]) == sign(out$vendor_log2FC), na.rm = TRUE),
    frac_within_0.01 = mean(abs(out[[nm]] - out$vendor_log2FC) < 0.01, na.rm = TRUE))))
  setorder(ltab, median_abs_diff)
  print(ltab)
  bl <- ltab[1]
  note_answer("6B", "fold-change formula and slot (inferred)",
              if (bl$median_abs_diff < 0.01) paste0(bl$candidate, " REPRODUCES their avg_log2FC")
              else if (bl$median_abs_diff < 0.1) paste0(bl$candidate, " is closest, not exact")
              else paste0("NO candidate reproduces it; closest is ", bl$candidate),
              sprintf("median |diff| %.4f, Pearson %.3f, sign agreement %.3f",
                      bl$median_abs_diff, bl$pearson, bl$sign_agreement))
  if (bl$sign_agreement < 0.9) {
    wrn(sprintf("sign agreement with the best fold-change candidate is only %.2f.", bl$sign_agreement))
    say("          That contradicts the orientation Phase 6 inferred from pct. Do not")
    say("          state a direction for the vendor's atac_log2FC until this is resolved.")
  }
}, error = function(e) wrn(paste0("Phase 7 failed: ", conditionMessage(e))))

# -----------------------------------------------------------------------------
# Cell 10: Phase 8, JASPAR motif names against the RNA assay
#
# The motif summary keeps a motif only if its TF is expressed in the cell type.
# That needs each JASPAR name to resolve to an RNA feature, and a third of Mmul8
# genes carry no symbol, so the size of that gap is measured here before the
# motif scripts are designed around it.
# -----------------------------------------------------------------------------

hdr("Phase 8: JASPAR motif names against the RNA assay")

tryCatch({
  if (!file.exists(JASPAR_MEME)) stop("not found: ", JASPAR_MEME)
  ml <- grep("^MOTIF", readLines(JASPAR_MEME, warn = FALSE), value = TRUE)
  if (!length(ml)) stop("no MOTIF lines in ", JASPAR_MEME)
  fld <- strsplit(trimws(ml), "[[:space:]]+")
  mot <- data.table(
    motif_id = vapply(fld, function(z) if (length(z) >= 2) z[2] else NA_character_, character(1)),
    motif_name = vapply(fld, function(z) if (length(z) >= 3) z[3] else
                                         if (length(z) >= 2) z[2] else NA_character_, character(1)))
  # Some exports write the name as MA0004.1.Arnt; strip a leading matrix id.
  mot[, tf_name := base::sub("^MA[0-9]+\\.[0-9]+\\.", "", motif_name)]
  mot[, tf_name := trimws(gsub("\\(.*\\)", "", tf_name))]
  say(sprintf("  %s motifs; first names: %s", fmt_n(nrow(mot)),
              paste(head(mot$tf_name, 8), collapse = ", ")))

  rna_names <- rownames(obj[["RNA"]])
  rna_up <- toupper(rna_names)
  n_ens_rna <- sum(grepl("^ENSMMUG", rna_names))
  say(sprintf("  RNA features: %s, of which %s (%.1f%%) are bare ENSMMUG ids",
              fmt_n(length(rna_names)), fmt_n(n_ens_rna),
              100 * n_ens_rna / length(rna_names)))

  # symbol -> RNA feature, first from the features themselves, then adding the
  # crosswalk for features that are only an Ensembl id.
  sym2feat <- setNames(rna_names, rna_up)
  sym2feat <- sym2feat[!duplicated(names(sym2feat))]
  n_added <- 0L
  if (file.exists(XWALK_TSV) && file.info(XWALK_TSV)$size > 0) {
    xw <- fread(XWALK_TSV, header = FALSE, sep = "\t", quote = "")
    if (ncol(xw) >= 2) {
      setnames(xw, 1:2, c("gene_id", "symbol"))
      xw[, gene_id := base::sub("\\..*$", "", gene_id)]
      xw <- xw[gene_id %in% rna_names & nzchar(symbol) & !grepl("^ENSMMUG", symbol)]
      xw <- xw[!toupper(symbol) %in% names(sym2feat)]
      xw <- xw[!duplicated(toupper(symbol))]
      n_added <- nrow(xw)
      sym2feat_xw <- c(sym2feat, setNames(xw$gene_id, toupper(xw$symbol)))
    } else sym2feat_xw <- sym2feat
    ok(sprintf("crosswalk adds %s symbols for RNA features that are bare Ensembl ids",
               fmt_n(n_added)))
  } else {
    sym2feat_xw <- sym2feat
    wrn(paste0("no crosswalk at ", XWALK_TSV, "; reporting the GTF's own symbols only"))
  }

  parts <- strsplit(toupper(mot$tf_name), "::", fixed = TRUE)
  mot[, n_subunits := lengths(parts)]
  mot[, resolved_gtf := vapply(parts, function(p) all(p %in% names(sym2feat)), logical(1))]
  mot[, resolved_with_crosswalk := vapply(parts, function(p) all(p %in% names(sym2feat_xw)), logical(1))]
  mot[, rna_features := vapply(parts, function(p)
        paste(ifelse(p %in% names(sym2feat_xw), sym2feat_xw[p], "NA"), collapse = "::"),
        character(1))]

  say(sprintf("  motifs whose TF(s) resolve by the GTF's symbols:  %s of %s (%.1f%%)",
              fmt_n(sum(mot$resolved_gtf)), fmt_n(nrow(mot)), 100 * mean(mot$resolved_gtf)))
  say(sprintf("  with the crosswalk added:                         %s of %s (%.1f%%)",
              fmt_n(sum(mot$resolved_with_crosswalk)), fmt_n(nrow(mot)),
              100 * mean(mot$resolved_with_crosswalk)))
  unres <- mot[resolved_with_crosswalk == FALSE]
  if (nrow(unres)) {
    say(sprintf("  unresolved (%d), first 40: %s", nrow(unres),
                paste(head(unres$tf_name, 40), collapse = ", ")))
  }
  note_answer("6A", "JASPAR motifs", fmt_n(nrow(mot)), JASPAR_MEME)
  note_answer("6A", "JASPAR motifs whose TF resolves in the RNA assay",
              sprintf("%d by GTF symbols, %d with the crosswalk, of %d",
                      sum(mot$resolved_gtf), sum(mot$resolved_with_crosswalk), nrow(mot)))

  # Detection preview in the reference cell type, to put numbers behind the
  # TF expression cutoff before one is chosen.
  ref <- REF_CELLTYPE[[TISSUE]]
  rna <- GetAssayData(obj, assay = "RNA", layer = "counts")
  # By NAME. The RNA assay's column order is not assumed to match md.
  ref_cells <- intersect(md$cell[as.character(md$celltype) == ref], colnames(rna))
  if (length(ref_cells) >= MIN_CELLS_GROUP) {
    feats <- unique(unlist(strsplit(mot[resolved_with_crosswalk == TRUE, rna_features], "::", fixed = TRUE)))
    feats <- intersect(feats, rownames(rna))
    det <- Matrix::rowSums(rna[feats, ref_cells, drop = FALSE] > 0) / length(ref_cells)
    mot[, min_detect_ref := vapply(strsplit(rna_features, "::", fixed = TRUE), function(f) {
      if (all(f %in% names(det))) min(det[f]) else NA_real_
    }, numeric(1))]
    subh(sprintf("TF detection in %s (%s cells): motifs kept at each cutoff",
                 ref, fmt_n(length(ref_cells))))
    say("  (a heterodimer counts only if every subunit clears the cutoff)")
    for (ct in TF_DETECT_CUTS) {
      k <- sum(mot$min_detect_ref >= ct, na.rm = TRUE)
      say(sprintf("    detected in at least %4.0f%% of cells: %4d of %d motifs",
                  100 * ct, k, nrow(mot)))
      note_answer("6A", sprintf("motifs with TF detected in >= %.0f%% of %s cells", 100 * ct, ref), k)
    }
  } else {
    wrn(sprintf("fewer than %d %s cells, so no detection preview", MIN_CELLS_GROUP, ref))
  }
  dump_csv(mot, sprintf("jaspar_tf_resolution_%s.csv", TISSUE))
}, error = function(e) wrn(paste0("Phase 8 failed: ", conditionMessage(e))))

# -----------------------------------------------------------------------------
# Cell 11: the answers, in one table
# -----------------------------------------------------------------------------

hdr("Answers")

ans <- rbindlist(ANSWERS$rows)
dump_csv(ans, sprintf("preflight_answers_%s.csv", TISSUE))
say("")
for (sct in unique(ans$section)) {
  subh(paste0("section ", sct))
  a <- ans[section == sct]
  for (i in seq_len(nrow(a))) {
    say(sprintf("  %-58s %s", a$question[i], a$answer[i]))
    if (nzchar(a$basis[i])) say(sprintf("  %-58s   (%s)", "", a$basis[i]))
  }
}

hdr("Done")
say(sprintf("  elapsed: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
say(sprintf("  output:  %s", OUT_DIR))
say("")
say("  Everything marked (inferred) was read back from numbers, because the vendor")
say("  supplied no methods. An inference that REPRODUCES their values is as good as")
say("  being told. One that is only 'closest' is a working assumption, and Layer A")
say("  of the recompute should then be labelled an approximation of their method.")

invisible(gc(FALSE))
