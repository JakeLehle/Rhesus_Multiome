#!/usr/bin/env Rscript
# =============================================================================
# ARC_11_annotate_peaks.R  <Brain|Colon>
#
# Classifies every consensus peak as promoter or distal, and assigns peaks to
# genes, under the rule agreed 2026-11-15. One table per tissue that every later
# script reads, so the definition lives in exactly one place.
#
#   source /master/jlehle/anaconda3/bin/activate multiome_R
#   Rscript /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_11_annotate_peaks.R Brain
#
#   sbatch --job-name=arc11_brain --partition=normal --cpus-per-task=2 --mem=32G \
#          --time=01:00:00 \
#          --output=/master/jlehle/WORKING/LOGS/arc11_annotate_Brain_%j.out \
#          --wrap="source /master/jlehle/anaconda3/bin/activate multiome_R && \
#                  Rscript /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome/ARC_11_annotate_peaks.R Brain"
#
# READ-ONLY on the object and the reference. Writes only into
#   /master/jlehle/WORKING/SC/fastq/Rhesus_Multiome_ANALYSIS/02_arc/11_peak_annotation/<tissue>/
#
# -----------------------------------------------------------------------------
# THE PROMOTER RULE (Jake, 2026-11-15)
# -----------------------------------------------------------------------------
#
#   window      1,500 bp upstream to 500 bp downstream of the TSS, strand-aware
#   TSS         EVERY annotated transcript start, not one per gene. A gene with
#               three transcripts has up to three promoter windows.
#   assignment  a peak is "promoter" if any part of it OVERLAPS a window.
#               Consensus peaks have a median width near 945 bp and some run to
#               10 kb, so a midpoint test against a 2 kb window drops wide peaks
#               that sit squarely on a TSS. ARC_13 will refine this with the
#               peak summit once one is computed.
#   shared      a peak overlapping windows of more than one gene keeps every
#               gene, one row per peak and gene, and is flagged.
#
# This is a general rule. A real promoter annotation needs histone ChIP
# (H3K4me3, H3K27ac), which does not exist for these animals, so "promoter" here
# means "within the conventional distance of an annotated transcript start" and
# should be described that way.
#
# Everything else is "distal". The nearest transcript start and its signed
# distance are recorded for every peak, so distal can be subdivided later
# without rerunning this.
#
# -----------------------------------------------------------------------------
# TWO OTHER ASSIGNMENTS ARE WRITTEN BESIDE IT, AND KEPT SEPARATE
# -----------------------------------------------------------------------------
#
# THE VENDOR'S WINDOW. Genohub linked a peak to a gene when the peak MIDPOINT
#   fell 20 kb upstream to 2 kb downstream of the GENE-level TSS. That answers
#   "which gene does this peak belong to", a different question from "is this
#   peak at a promoter". It is what the pathway tier of the motif analysis uses
#   (plan decision D8), so it is written to its own table.
#
# THE OLD RULE. ARC_05 and ARC_06 still call a peak promoter when its midpoint
#   is within 2 kb of the gene-level TSS, and will until they are remade. That
#   class is carried here as region_class_old2kb purely so the two can be
#   compared. Promoter counts from ARC_05 or ARC_06 tables are NOT comparable
#   with counts from this script.
#
# -----------------------------------------------------------------------------
# GENE NAMES
# -----------------------------------------------------------------------------
#
# A third of Mmul8 genes carry no symbol in the GTF. The symbol comes from the
# GTF where it has one, from the ARC_08 crosswalk where it does not, and falls
# back to the Ensembl id. symbol_source says which. Tables are keyed on gene_id
# throughout, because 92 crosswalked symbols collide with existing ones.
#
# Jake Lehle, 2026-11
# =============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(rtracklayer)
  library(data.table)
})

# -----------------------------------------------------------------------------
# Cell 1: parameters
# -----------------------------------------------------------------------------

ANALYSIS_ROOT <- "/master/jlehle/WORKING/SC/fastq/Rhesus_Multiome_ANALYSIS"
OBJ_ROOT      <- file.path(ANALYSIS_ROOT, "02_arc", "04_objects")
OUT_ROOT      <- file.path(ANALYSIS_ROOT, "02_arc", "11_peak_annotation")

REF_DIR   <- "/master/jlehle/WORKING/REFS/Mmul8"
GTF       <- file.path(REF_DIR, "genes.gtf")
XWALK_TSV <- file.path(REF_DIR, "ensmmug_to_symbol.tsv")

# The promoter rule.
PROMOTER_UP   <- 1500
PROMOTER_DOWN <- 500
PROMOTER_RULE <- sprintf("any transcript TSS, -%d/+%d bp, peak overlap",
                         PROMOTER_UP, PROMOTER_DOWN)

# The vendor's peak-to-gene window: gene-level TSS, peak midpoint.
VENDOR_UP   <- 20000
VENDOR_DOWN <- 2000

# The rule still inside ARC_05 and ARC_06, for comparison only.
OLD_FLANK <- 2000

# Vendor peak ids keep the 0-based BED start; ours are 1-based (ARC_09).
VENDOR_START_SHIFT <- 1L

# Genes and peaks printed at the end, because earlier claims rest on them.
SPOT_GENES <- list(Brain = c("NRP1", "VSIG4", "FOLR2"),
                   Colon = c("ISG15", "STAT1", "MX1"))
SPOT_PEAKS <- list(Brain = c("chr9-33563188-33564105"), Colon = character(0))

# -----------------------------------------------------------------------------
# Cell 2: plumbing
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: ARC_11_annotate_peaks.R <Brain|Colon>")
TISSUE <- args[1]
if (!TISSUE %in% c("Brain", "Colon")) stop("tissue must be Brain or Colon")

say  <- function(...) cat(paste0(..., "\n"))
hdr  <- function(x) { say(""); say(strrep("=", 76)); say(x); say(strrep("=", 76)) }
subh <- function(x) { say(""); say(paste0("--- ", x, " ---")) }
ok   <- function(x) say(paste0("  [ok]    ", x))
wrn  <- function(x) say(paste0("  [warn]  ", x))
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)

for (fn in c("say", "hdr", "subh", "ok", "wrn", "fmt_n", "dump_csv")) {
  if (exists(fn, envir = baseenv(), inherits = FALSE)) {
    stop("helper '", fn, "' collides with base::", fn, ". Rename it.")
  }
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
hdr(paste0("ARC_11_annotate_peaks : ", TISSUE))
say(paste0("host:     ", Sys.info()[["nodename"]]))
say(paste0("started:  ", format(t_start, "%Y-%m-%d %H:%M:%S")))
say(paste0("out:      ", OUT_DIR))
say(paste0("promoter: ", PROMOTER_RULE))

# -----------------------------------------------------------------------------
# Cell 3: Phase 1, the peaks
# -----------------------------------------------------------------------------

hdr("Phase 1: consensus peaks")

rds <- file.path(OBJ_ROOT, TISSUE, paste0("seurat_", TISSUE, "_rebuilt.rds"))
if (!file.exists(rds)) stop("not found: ", rds)
say(paste0("  reading ", rds))
obj <- readRDS(rds)
peak_names <- rownames(obj[["ATAC"]])
rm(obj); invisible(gc(FALSE))

if (!all(grepl("^chr[0-9XYM]+-[0-9]+-[0-9]+$", peak_names))) {
  bad <- peak_names[!grepl("^chr[0-9XYM]+-[0-9]+-[0-9]+$", peak_names)]
  stop("peak names are not all chr-start-end, e.g. ", paste(head(bad, 3), collapse = ", "))
}
pp <- tstrsplit(peak_names, "-", fixed = TRUE)
PK <- data.table(pk_i = seq_along(peak_names), peak_id = peak_names,
                 chrom = pp[[1]], start = as.integer(pp[[2]]), end = as.integer(pp[[3]]))
rm(pp)
PK[, width := end - start + 1L]     # true width; peaks_da tables use end - start, one less
PK[, mid := (start + end) %/% 2L]
PK[, vendor_style_id := paste0(chrom, "-", start - VENDOR_START_SHIFT, "-", end)]
pk_gr  <- GRanges(PK$chrom, IRanges(PK$start, PK$end))
mid_gr <- GRanges(PK$chrom, IRanges(PK$mid, PK$mid))
ok(sprintf("%s peaks on %d contigs; width median %s, 95th percentile %s, max %s",
           fmt_n(nrow(PK)), uniqueN(PK$chrom), fmt_n(stats::median(PK$width)),
           fmt_n(as.integer(stats::quantile(PK$width, 0.95))), fmt_n(max(PK$width))))

# -----------------------------------------------------------------------------
# Cell 4: Phase 2, transcripts, TSSs and gene names
# -----------------------------------------------------------------------------

hdr("Phase 2: transcript starts from the GTF")

if (!file.exists(GTF)) stop("not found: ", GTF)
say(paste0("  reading ", GTF))
gtf <- rtracklayer::import(GTF)
mc <- names(mcols(gtf))
if (!"gene_id" %in% mc) stop("the GTF has no gene_id attribute")
if (!"transcript_id" %in% mc) stop("the GTF has no transcript_id attribute, so transcript starts cannot be found")
say(sprintf("  %s records; feature types: %s", fmt_n(length(gtf)),
            paste(sprintf("%s %s", names(table(gtf$type)), fmt_n(as.integer(table(gtf$type)))),
                  collapse = ", ")))

as_tx_table <- function(g) {
  data.table(chrom = as.character(seqnames(g)), start = start(g), end = end(g),
             strand = as.character(strand(g)), gene_id = as.character(g$gene_id),
             tx_id = as.character(g$transcript_id),
             gene_name = if ("gene_name" %in% mc) as.character(g$gene_name) else NA_character_)
}
tx_rec <- gtf[!is.na(gtf$type) & gtf$type == "transcript"]
if (length(tx_rec)) {
  TX <- as_tx_table(tx_rec)
  ok(sprintf("%s transcript records", fmt_n(nrow(TX))))
} else {
  # Some filtered GTFs keep exons only. A transcript is then the span of its exons.
  wrn("the GTF has no 'transcript' records; deriving each transcript from the span of its exons")
  ex <- as_tx_table(gtf[!is.na(gtf$type) & gtf$type == "exon" & !is.na(gtf$transcript_id)])
  if (!nrow(ex)) stop("no transcript and no exon records in the GTF")
  TX <- ex[, .(chrom = chrom[1], start = min(start), end = max(end), strand = strand[1],
               gene_id = gene_id[1], gene_name = gene_name[1]), by = tx_id]
}
rm(gtf, tx_rec); invisible(gc(FALSE))

# Contig names must match the peaks.
if (!any(grepl("^chr", TX$chrom))) {
  wrn("GTF contigs carry no chr prefix; adding it (MT becomes chrM)")
  TX[, chrom := fifelse(chrom == "MT", "chrM", paste0("chr", chrom))]
}
n_before <- nrow(TX)
TX <- TX[strand %in% c("+", "-") & !is.na(tx_id) & !is.na(gene_id)]
if (nrow(TX) < n_before) {
  say(sprintf("  dropped %s transcript(s) with no strand or no id", fmt_n(n_before - nrow(TX))))
}
off_contig <- TX[!chrom %in% unique(PK$chrom), .N, by = chrom]
if (nrow(off_contig)) {
  say(sprintf("  transcripts on contigs with no peaks (kept out of every table): %s",
              paste(sprintf("%s %s", off_contig$chrom, fmt_n(off_contig$N)), collapse = ", ")))
  TX <- TX[chrom %in% unique(PK$chrom)]
}
TX[, tss := fifelse(strand == "+", start, end)]

# Gene names: GTF, then the ARC_08 crosswalk, then the Ensembl id.
XW <- character(0)
if (file.exists(XWALK_TSV) && file.info(XWALK_TSV)$size > 0) {
  xw <- fread(XWALK_TSV, header = FALSE, sep = "\t", quote = "", fill = TRUE)
  if (ncol(xw) >= 2) {
    # Find the id column by content, since the file may or may not have a header
    # and BioMart exports do not fix the column order.
    is_id <- vapply(xw, function(v) mean(grepl("^ENSMMUG", as.character(v))), numeric(1))
    id_col <- which.max(is_id); sym_col <- setdiff(seq_len(ncol(xw)), id_col)[1]
    xw <- data.table(gene_id = base::sub("\\..*$", "", as.character(xw[[id_col]])),
                     symbol = trimws(as.character(xw[[sym_col]])))
    xw <- xw[grepl("^ENSMMUG", gene_id) & nzchar(symbol) & !is.na(symbol) &
             !grepl("^ENSMMUG", symbol)]
    xw <- xw[!duplicated(gene_id)]
    XW <- setNames(xw$symbol, xw$gene_id)
    ok(sprintf("crosswalk: %s gene ids with a symbol", fmt_n(length(XW))))
  } else wrn(paste0("crosswalk has fewer than two columns: ", XWALK_TSV))
} else {
  wrn(paste0("no crosswalk at ", XWALK_TSV, "; unnamed genes keep their Ensembl id"))
}

GENES <- TX[, .(chrom = chrom[1],
                strand = names(sort(table(strand), decreasing = TRUE))[1],
                gstart = min(start), gend = max(end),
                n_tx = uniqueN(tx_id), n_tss = uniqueN(tss),
                gtf_name = gene_name[1]), by = gene_id]
GENES[, gene_tss := fifelse(strand == "+", gstart, gend)]
GENES[, has_gtf_name := !is.na(gtf_name) & nzchar(gtf_name) & !grepl("^ENSMMUG", gtf_name)]
GENES[, xw_name := unname(XW[gene_id])]
GENES[, symbol := fifelse(has_gtf_name, gtf_name, fifelse(!is.na(xw_name), xw_name, gene_id))]
GENES[, symbol_source := fifelse(has_gtf_name, "gtf",
                          fifelse(!is.na(xw_name), "crosswalk", "ensembl_id"))]
SYM <- setNames(GENES$symbol, GENES$gene_id)
SRC <- setNames(GENES$symbol_source, GENES$gene_id)

TSS <- unique(TX[, .(gene_id, chrom, strand, tss)])
ok(sprintf("%s genes, %s transcripts, %s distinct transcript starts",
           fmt_n(nrow(GENES)), fmt_n(nrow(TX)), fmt_n(nrow(TSS))))
say(sprintf("  genes with more than one distinct TSS: %s (%.1f%%); most on one gene: %d",
            fmt_n(sum(GENES$n_tss > 1)), 100 * mean(GENES$n_tss > 1), max(GENES$n_tss)))
print(GENES[, .(genes = .N), by = symbol_source][order(-genes)])
n_coll <- GENES[, .N, by = symbol][N > 1, .N]
if (n_coll) say(sprintf("  %s symbol(s) are shared by more than one gene id; tables are keyed on gene_id", fmt_n(n_coll)))

# -----------------------------------------------------------------------------
# Cell 5: Phase 3, the promoter rule
# -----------------------------------------------------------------------------

hdr("Phase 3: promoter peaks")

TSS[, p_start := pmax(1L, as.integer(fifelse(strand == "+", tss - PROMOTER_UP, tss - PROMOTER_DOWN)))]
TSS[, p_end   := as.integer(fifelse(strand == "+", tss + PROMOTER_DOWN, tss + PROMOTER_UP))]
prom_gr <- GRanges(TSS$chrom, IRanges(TSS$p_start, TSS$p_end))

ov <- findOverlaps(pk_gr, prom_gr, ignore.strand = TRUE)
H <- data.table(pk_i = queryHits(ov), ts_i = subjectHits(ov))
H[, `:=`(gene_id = TSS$gene_id[ts_i], strand = TSS$strand[ts_i], tss = TSS$tss[ts_i])]
# Signed offset of the peak midpoint from the TSS; negative is upstream.
H[, mid_offset := (PK$mid[pk_i] - tss) * fifelse(strand == "+", 1L, -1L)]
H[, inside := tss >= PK$start[pk_i] & tss <= PK$end[pk_i]]

PAIRS <- H[, {
  k <- which.min(abs(mid_offset))
  .(gene_strand = strand[1], n_tss_in_window = .N, nearest_tss = tss[k],
    mid_offset_bp = mid_offset[k], tss_inside_peak = any(inside))
}, by = .(pk_i, gene_id)]
PAIRS[, `:=`(peak_id = PK$peak_id[pk_i], symbol = unname(SYM[gene_id]),
             symbol_source = unname(SRC[gene_id]))]
PAIRS[, n_genes_at_peak := uniqueN(gene_id), by = pk_i]
PAIRS[, shared_promoter := n_genes_at_peak > 1]

PP <- PAIRS[, .(n_promoter_genes = uniqueN(gene_id),
                promoter_genes = paste(unique(symbol), collapse = ";"),
                promoter_gene_ids = paste(unique(gene_id), collapse = ";"),
                promoter_tss_inside_peak = any(tss_inside_peak),
                promoter_min_abs_offset_bp = min(abs(mid_offset_bp))), by = pk_i]
PK <- merge(PK, PP, by = "pk_i", all.x = TRUE)
setorder(PK, pk_i)
PK[, region_class := fifelse(is.na(n_promoter_genes), "distal", "promoter")]
PK[is.na(n_promoter_genes), n_promoter_genes := 0L]
PK[, shared_promoter := n_promoter_genes > 1]

n_prom <- sum(PK$region_class == "promoter")
ok(sprintf("%s of %s peaks are promoter (%.1f%%); %s are distal",
           fmt_n(n_prom), fmt_n(nrow(PK)), 100 * n_prom / nrow(PK), fmt_n(nrow(PK) - n_prom)))
say(sprintf("  promoter peaks that contain a TSS:           %s (%.1f%% of promoter peaks)",
            fmt_n(sum(PK$promoter_tss_inside_peak, na.rm = TRUE)),
            100 * sum(PK$promoter_tss_inside_peak, na.rm = TRUE) / max(1, n_prom)))
say(sprintf("  promoter peaks shared by more than one gene: %s", fmt_n(sum(PK$shared_promoter))))
say(sprintf("  genes with at least one promoter peak:       %s of %s (%.1f%%)",
            fmt_n(uniqueN(PAIRS$gene_id)), fmt_n(nrow(GENES)),
            100 * uniqueN(PAIRS$gene_id) / nrow(GENES)))

# Nearest transcript start for EVERY peak, so distal can be subdivided later.
tss_gr <- GRanges(TSS$chrom, IRanges(TSS$tss, TSS$tss))
nn <- nearest(pk_gr, tss_gr, ignore.strand = TRUE)
has_nn <- !is.na(nn)
PK[, `:=`(nearest_tss_gene_id = NA_character_, nearest_tss_gene = NA_character_,
          nearest_tss_distance_bp = NA_integer_, nearest_tss_mid_offset_bp = NA_integer_)]
PK[has_nn, `:=`(
  nearest_tss_gene_id = TSS$gene_id[nn[has_nn]],
  nearest_tss_gene = unname(SYM[TSS$gene_id[nn[has_nn]]]),
  # 0 when the TSS lies inside the peak
  nearest_tss_distance_bp = as.integer(distance(pk_gr[has_nn], tss_gr[nn[has_nn]],
                                                ignore.strand = TRUE)),
  nearest_tss_mid_offset_bp = as.integer((mid - TSS$tss[nn[has_nn]]) *
                                         fifelse(TSS$strand[nn[has_nn]] == "+", 1L, -1L)))]
subh("distance from each DISTAL peak to its nearest transcript start")
dd <- PK[region_class == "distal" & !is.na(nearest_tss_distance_bp), nearest_tss_distance_bp]
brk <- c(0, 2000, 10000, 50000, 100000, Inf)
lab <- c("under 2 kb", "2 to 10 kb", "10 to 50 kb", "50 to 100 kb", "over 100 kb")
tb <- table(cut(dd, breaks = brk, labels = lab, right = FALSE))
for (i in seq_along(tb)) {
  say(sprintf("    %-14s %8s  (%.1f%%)", names(tb)[i], fmt_n(as.integer(tb[i])),
              100 * as.integer(tb[i]) / length(dd)))
}

# -----------------------------------------------------------------------------
# Cell 6: Phase 4, the vendor's peak-to-gene window, and the old rule
# -----------------------------------------------------------------------------

hdr("Phase 4: vendor peak-to-gene window (gene-level TSS, peak midpoint)")

GENES[, v_start := pmax(1L, as.integer(fifelse(strand == "+", gene_tss - VENDOR_UP, gene_tss - VENDOR_DOWN)))]
GENES[, v_end   := as.integer(fifelse(strand == "+", gene_tss + VENDOR_DOWN, gene_tss + VENDOR_UP))]
vwin_gr <- GRanges(GENES$chrom, IRanges(GENES$v_start, GENES$v_end))
ov2 <- findOverlaps(mid_gr, vwin_gr, ignore.strand = TRUE)
VP <- data.table(pk_i = queryHits(ov2), g_i = subjectHits(ov2))
VP[, `:=`(peak_id = PK$peak_id[pk_i], gene_id = GENES$gene_id[g_i],
          symbol = GENES$symbol[g_i], symbol_source = GENES$symbol_source[g_i],
          gene_strand = GENES$strand[g_i])]
VP[, dist_to_gene_tss_bp := as.integer((PK$mid[pk_i] - GENES$gene_tss[g_i]) *
                                       fifelse(GENES$strand[g_i] == "+", 1L, -1L))]
VP[, is_nearest_gene := abs(dist_to_gene_tss_bp) == min(abs(dist_to_gene_tss_bp)), by = pk_i]
VP[, region_class := PK$region_class[pk_i]]

VV <- VP[, .(n_vendor_window_genes = uniqueN(gene_id),
             vendor_window_genes = paste(unique(symbol), collapse = ";"),
             vendor_nearest_gene = symbol[which.min(abs(dist_to_gene_tss_bp))],
             vendor_nearest_dist_bp = dist_to_gene_tss_bp[which.min(abs(dist_to_gene_tss_bp))],
             old2kb = any(abs(dist_to_gene_tss_bp) <= OLD_FLANK)), by = pk_i]
PK <- merge(PK, VV, by = "pk_i", all.x = TRUE)
setorder(PK, pk_i)
PK[is.na(n_vendor_window_genes), n_vendor_window_genes := 0L]
PK[, region_class_old2kb := fifelse(!is.na(old2kb) & old2kb, "promoter", "distal")]
PK[, old2kb := NULL]

ok(sprintf("%s peaks fall in at least one gene's window (%.1f%%); %s peak-gene pairs",
           fmt_n(sum(PK$n_vendor_window_genes > 0)),
           100 * mean(PK$n_vendor_window_genes > 0), fmt_n(nrow(VP))))

subh("new promoter rule against the rule still in ARC_05 and ARC_06")
say(sprintf("  rows: %s    columns: gene-level TSS, midpoint within %d bp", PROMOTER_RULE, OLD_FLANK))
xt <- PK[, .N, by = .(new_rule = region_class, old_rule = region_class_old2kb)][order(new_rule, old_rule)]
print(xt)
n_both <- xt[new_rule == "promoter" & old_rule == "promoter", sum(N)]
n_new_only <- xt[new_rule == "promoter" & old_rule == "distal", sum(N)]
n_old_only <- xt[new_rule == "distal" & old_rule == "promoter", sum(N)]
say(sprintf("  promoter under both: %s;  new rule only: %s;  old rule only: %s",
            fmt_n(n_both), fmt_n(n_new_only), fmt_n(n_old_only)))
say("  'new only' is mostly alternative transcript starts and wide peaks that span a TSS.")
say("  'old only' is mostly peaks 0.5 to 2 kb into the gene body, or 1.5 to 2 kb upstream.")

# -----------------------------------------------------------------------------
# Cell 7: write
# -----------------------------------------------------------------------------

hdr("Output")

PK[, promoter_rule := PROMOTER_RULE]
out_cols <- c("peak_id", "vendor_style_id", "chrom", "start", "end", "width",
              "region_class", "n_promoter_genes", "promoter_genes", "promoter_gene_ids",
              "shared_promoter", "promoter_tss_inside_peak", "promoter_min_abs_offset_bp",
              "nearest_tss_gene", "nearest_tss_gene_id", "nearest_tss_distance_bp",
              "nearest_tss_mid_offset_bp",
              "n_vendor_window_genes", "vendor_window_genes", "vendor_nearest_gene",
              "vendor_nearest_dist_bp", "region_class_old2kb", "promoter_rule")
dump_csv(PK[, ..out_cols], "peak_annotation")
dump_csv(PAIRS[, .(peak_id, gene_id, symbol, symbol_source, gene_strand, n_tss_in_window,
                   nearest_tss, mid_offset_bp, tss_inside_peak, shared_promoter)],
         "peak_promoter_pairs")
dump_csv(VP[, .(peak_id, gene_id, symbol, symbol_source, gene_strand, dist_to_gene_tss_bp,
                is_nearest_gene, region_class)],
         "peak_gene_vendor_window")
dump_csv(GENES[, .(gene_id, symbol, symbol_source, chrom, strand, gene_start = gstart,
                   gene_end = gend, gene_tss, n_transcripts = n_tx, n_distinct_tss = n_tss)],
         "genes")

# -----------------------------------------------------------------------------
# Cell 8: spot checks
# -----------------------------------------------------------------------------

hdr("Spot checks")

for (gs in SPOT_GENES[[TISSUE]]) {
  g <- GENES[toupper(symbol) == toupper(gs)]
  if (!nrow(g)) { say(sprintf("  %s: no gene with this symbol in the annotation", gs)); next }
  for (i in seq_len(nrow(g))) {
    gi <- g[i]
    pr <- PAIRS[gene_id == gi$gene_id][order(mid_offset_bp)]
    vw <- VP[gene_id == gi$gene_id]
    say(sprintf("  %s (%s, %s strand, %s:%s-%s, %d transcript(s), %d distinct TSS)",
                gi$symbol, gi$gene_id, gi$strand, gi$chrom, fmt_n(gi$gstart), fmt_n(gi$gend),
                gi$n_tx, gi$n_tss))
    say(sprintf("    peaks in the vendor window: %d, of which promoter under the new rule: %d",
                nrow(vw), sum(vw$region_class == "promoter")))
    if (nrow(pr)) {
      for (j in seq_len(nrow(pr))) {
        say(sprintf("    promoter peak %s  midpoint %+d bp from its nearest TSS  %s%s",
                    pr$peak_id[j], pr$mid_offset_bp[j],
                    if (pr$tss_inside_peak[j]) "TSS inside the peak" else "TSS outside the peak",
                    if (pr$shared_promoter[j]) "  [shared with another gene]" else ""))
      }
    } else say("    no promoter peak")
  }
}
for (pkid in SPOT_PEAKS[[TISSUE]]) {
  r <- PK[peak_id == pkid]
  if (!nrow(r)) { say(sprintf("  %s: not in the consensus set", pkid)); next }
  say(sprintf("  %s  (%s bp): %s under the new rule, %s under the old rule",
              pkid, fmt_n(r$width), r$region_class, r$region_class_old2kb))
  say(sprintf("    promoter gene(s): %s;  nearest TSS %s at %s bp (midpoint offset %+d)",
              if (is.na(r$promoter_genes)) "none" else r$promoter_genes,
              r$nearest_tss_gene, fmt_n(r$nearest_tss_distance_bp), r$nearest_tss_mid_offset_bp))
}

writeLines(c(
  "ARC_11_annotate_peaks manifest",
  paste0("tissue:           ", TISSUE),
  paste0("written:          ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("promoter rule:    ", PROMOTER_RULE),
  "                  a general rule; no histone ChIP exists for these animals",
  paste0("vendor window:    gene-level TSS, peak midpoint, -", VENDOR_UP, "/+", VENDOR_DOWN, " bp"),
  paste0("old rule column:  region_class_old2kb = gene-level TSS, midpoint within ", OLD_FLANK,
         " bp (ARC_05 / ARC_06, comparison only)"),
  paste0("GTF:              ", GTF),
  paste0("crosswalk:        ", XWALK_TSV, " (", length(XW), " ids)"),
  paste0("peaks:            ", nrow(PK), "; promoter ", n_prom, "; distal ", nrow(PK) - n_prom),
  paste0("genes / tx / TSS: ", nrow(GENES), " / ", nrow(TX), " / ", nrow(TSS))
), file.path(OUT_DIR, paste0("MANIFEST_", TISSUE, ".txt")))

hdr("Done")
say(sprintf("  elapsed: %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
say(sprintf("  output:  %s", OUT_DIR))
say("")
say("  peak_annotation is one row per peak and is what later scripts join on.")
say("  peak_promoter_pairs is one row per peak and gene under the promoter rule.")
say("  peak_gene_vendor_window is the vendor's peak-to-gene link, for the pathway tier.")
invisible(gc(FALSE))
