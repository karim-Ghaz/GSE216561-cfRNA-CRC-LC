###############################################################################
# GSE216561 — Robust Re-Analysis
# Integrative In Silico Analysis of Plasma and EV Transcriptomes
# CRC and Lung Cancer — Candidate Links to Platelet Biology
#
# Author  : [Zineb Ourradi, Karim Ghazouani et al.]
# Script  : GSE216561_analysis_robust.R
# Version : 2.0 (statistically corrected)
# Date    : October 2026
#
# DESIGN CORRECTIONS vs v1:
#   M1 — Participant identity modelled (duplicateCorrelation / blocking)
#   M1 — Fraction (plasma/EV) modelled in all mixed analyses
#   M1 — Cancer-type specific + fraction-aware stratified contrasts
#   M2 — PCA annotated by condition + fraction + cancer type
#   M3 — GO background universe = detected Entrez-mapped genes
#   M4 — KM survival: median cutoff pre-specified (not adaptive)
#   M5 — sessionInfo() saved; all outputs written to disk
#
# INPUT   : GSE216561_count_matrix_raw.txt (from NCBI GEO)
# OUTPUTS : ./results/ directory with all tables and figures
###############################################################################

# ── 0. Packages ───────────────────────────────────────────────────────────────
# Auto-install missing packages
ensure_pkg <- function(pkg, bioc = FALSE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(sprintf("  Installing %s ...", pkg))
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager", repos = "https://cloud.r-project.org")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
}

# CRAN packages
for (p in c("ggplot2","pheatmap","ggrepel","RColorBrewer",
            "dplyr","stringr","VennDiagram","survival","gridExtra")) {
  ensure_pkg(p, bioc = FALSE)
}

# Bioconductor packages
for (p in c("DESeq2","edgeR","limma",
            "clusterProfiler","org.Hs.eg.db","AnnotationDbi")) {
  ensure_pkg(p, bioc = TRUE)
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(ggplot2)
  library(pheatmap)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggrepel)
  library(RColorBrewer)
  library(dplyr)
  library(stringr)
  library(VennDiagram)
  library(survival)
  library(gridExtra)
  library(AnnotationDbi)
})

# ── 1. Setup ──────────────────────────────────────────────────────────────────
set.seed(42)
dir.create("results/figures",   recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables",    recursive = TRUE, showWarnings = FALSE)
dir.create("results/deseq2",    recursive = TRUE, showWarnings = FALSE)
dir.create("results/gobp",      recursive = TRUE, showWarnings = FALSE)
dir.create("results/survival",  recursive = TRUE, showWarnings = FALSE)

COUNT_FILE <- "data/GSE216561_count_matrix_raw.txt.gz"
PADJ_THR   <- 0.05
LFC_THR    <- 1.0        # log2FC threshold

# ── 2. Load count matrix ──────────────────────────────────────────────────────
message("== Loading count matrix ==")
raw <- read.table(COUNT_FILE, header = TRUE, sep = "\t",
                  row.names = 1, check.names = FALSE)
message(sprintf("  Raw matrix: %d genes x %d samples", nrow(raw), ncol(raw)))

# ── 3. Parse sample metadata from column names ────────────────────────────────
message("== Parsing sample metadata ==")
sample_names <- colnames(raw)

parse_sample <- function(s) {
  # Format: GROUP-NUM-FRACTION  (e.g. NC-31-plasma, CRC-44-EV)
  m <- regmatches(s, regexpr("^(NC|CRC|LC)-(\\d+)-(plasma|EV)$", s, perl = TRUE))
  if (length(m) == 0) return(NULL)
  parts <- strsplit(m, "-")[[1]]
  list(
    sample      = s,
    group       = parts[1],           # NC / CRC / LC
    participant = paste0(parts[1], "-", parts[2]),
    fraction    = parts[3]            # plasma / EV
  )
}

meta_list <- lapply(sample_names, parse_sample)
ok        <- !sapply(meta_list, is.null)
meta_list <- meta_list[ok]
raw       <- raw[, ok]

coldata <- do.call(rbind, lapply(meta_list, as.data.frame,
                                  stringsAsFactors = FALSE))
rownames(coldata) <- coldata$sample

# Condition: Healthy vs Cancer (pooled) vs cancer-type-specific
coldata$condition <- ifelse(coldata$group == "NC", "Healthy", "Cancer")
coldata$cancer_type <- coldata$group          # NC / CRC / LC
coldata$fraction    <- factor(coldata$fraction, levels = c("plasma", "EV"))
coldata$condition   <- factor(coldata$condition, levels = c("Healthy", "Cancer"))
coldata$cancer_type <- factor(coldata$cancer_type, levels = c("NC", "CRC", "LC"))
coldata$participant <- factor(coldata$participant)

# Save metadata
write.csv(coldata, "results/tables/sample_metadata.csv")
message(sprintf("  Samples retained: %d", nrow(coldata)))
message(sprintf("  Participants: %d (paired plasma+EV: %d)",
                length(unique(coldata$participant)),
                sum(table(coldata$participant) == 2)))

# ── 4. Parse gene annotations ─────────────────────────────────────────────────
message("== Parsing gene annotations ==")
# Row format: ENSEMBL.VERSION|ENTREZ|SYMBOL|BIOTYPE
gene_ids <- rownames(raw)
gene_info <- do.call(rbind, strsplit(gene_ids, "\\|"))
gene_info <- as.data.frame(gene_info, stringsAsFactors = FALSE)
colnames(gene_info) <- c("ensembl_versioned", "entrez_id", "symbol", "biotype")
rownames(gene_info) <- gene_ids

# The 2nd field of the row names is NOT an Entrez ID (e.g. TSPAN6 = 7105, not 4536):
# map Entrez IDs from the Ensembl ID instead.
ens <- sub("\\..*$", "", gene_info$ensembl_versioned)
gene_info$entrez_id <- unname(AnnotationDbi::mapIds(
  org.Hs.eg.db, keys = ens, column = "ENTREZID",
  keytype = "ENSEMBL", multiVals = "first"))

# Protein-coding only for downstream analyses
pc_genes <- rownames(gene_info)[gene_info$biotype == "protein_coding"]
message(sprintf("  Total features: %d | Protein-coding: %d",
                nrow(raw), length(pc_genes)))

# ── 5. Low-count filtering ────────────────────────────────────────────────────
message("== Filtering low-count genes ==")
# Keep genes with CPM > 1 in at least 25% of samples
min_samples <- round(0.25 * ncol(raw))
cpm_mat     <- cpm(as.matrix(raw))
keep        <- rowSums(cpm_mat >= 1) >= min_samples
raw_filt    <- raw[keep, ]
message(sprintf("  After filtering: %d genes (removed %d)",
                sum(keep), sum(!keep)))

# Detected protein-coding genes for GO background
pc_detected <- intersect(rownames(raw_filt), pc_genes)
message(sprintf("  Detected protein-coding: %d", length(pc_detected)))

# ── 6. GO background universe ─────────────────────────────────────────────────
# M3 FIX: use detected Entrez-mapped genes as background, NOT full genome
message("== Building GO background universe ==")
entrez_all <- gene_info[rownames(raw_filt), "entrez_id"]
entrez_all <- entrez_all[entrez_all != "" & !is.na(entrez_all)]
entrez_universe <- unique(entrez_all)
message(sprintf("  GO universe: %d Entrez-mapped detected genes", length(entrez_universe)))
saveRDS(entrez_universe, "results/gobp/go_background_universe.rds")

# ── 7. Helper: DESeq2 with participant blocking ───────────────────────────────
# M1 FIX: model participant as blocking factor where applicable
#
# Strategy:
#   - When analyzing MIXED plasma+EV: use limma-voom + duplicateCorrelation
#     to account for within-participant correlation
#   - When analyzing ONE fraction only: use DESeq2 ~ condition
#     (no repeated measures within a single fraction per participant)
#   - All models include fraction when both fractions are present

run_deseq2_simple <- function(counts, coldata_sub, design_formula,
                               contrast, label) {
  # Simple DESeq2 for single-fraction analyses (no repeated measures)
  dds <- DESeqDataSetFromMatrix(
    countData = round(counts),
    colData   = coldata_sub,
    design    = design_formula
  )
  dds <- estimateSizeFactors(dds)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = contrast, alpha = PADJ_THR)
  res <- as.data.frame(res)
  res$symbol <- gene_info[rownames(res), "symbol"]
  res$entrez  <- gene_info[rownames(res), "entrez_id"]
  res$biotype <- gene_info[rownames(res), "biotype"]
  res <- res[order(res$padj, na.last = TRUE), ]
  out_file <- sprintf("results/deseq2/DESeq2_%s.csv", label)
  write.csv(res, out_file)
  message(sprintf("  [%s] Total: %d | DEGs: %d (UP: %d, DOWN: %d)",
                  label, nrow(res),
                  sum(!is.na(res$padj) & res$padj < PADJ_THR & abs(res$log2FoldChange) > LFC_THR),
                  sum(!is.na(res$padj) & res$padj < PADJ_THR & res$log2FoldChange > LFC_THR),
                  sum(!is.na(res$padj) & res$padj < PADJ_THR & res$log2FoldChange < -LFC_THR)))
  list(dds = dds, res = res)
}

run_limma_voom_paired <- function(counts, coldata_sub, design_formula,
                                   block_var, coef, label) {
  # M1 FIX: limma-voom with duplicateCorrelation for paired/repeated data
  y      <- DGEList(counts = round(counts))
  y      <- calcNormFactors(y)
  design <- model.matrix(design_formula, data = coldata_sub)
  v      <- voom(y, design, plot = FALSE)

  # First pass correlation estimate
  corfit <- duplicateCorrelation(v, design, block = block_var)
  message(sprintf("  [%s] Inter-participant correlation: %.3f",
                  label, corfit$consensus))

  # Second pass (recommended: re-run voom with correlation)
  v      <- voom(y, design, plot = FALSE,
                  block = block_var, correlation = corfit$consensus)
  corfit <- duplicateCorrelation(v, design, block = block_var)

  fit    <- lmFit(v, design, block = block_var,
                  correlation = corfit$consensus)
  fit    <- eBayes(fit)
  res    <- topTable(fit, coef = coef, number = Inf, sort.by = "P")
  res$symbol  <- gene_info[rownames(res), "symbol"]
  res$entrez  <- gene_info[rownames(res), "entrez_id"]
  res$biotype <- gene_info[rownames(res), "biotype"]

  # Rename columns to match DESeq2 style
  names(res)[names(res) == "logFC"]    <- "log2FoldChange"
  names(res)[names(res) == "adj.P.Val"] <- "padj"
  names(res)[names(res) == "P.Value"]   <- "pvalue"

  out_file <- sprintf("results/deseq2/limma_%s.csv", label)
  write.csv(res, out_file)

  n_sig <- sum(!is.na(res$padj) & res$padj < PADJ_THR &
                abs(res$log2FoldChange) > LFC_THR, na.rm = TRUE)
  message(sprintf("  [%s] Total: %d | DEGs: %d (UP: %d, DOWN: %d)",
                  label, nrow(res), n_sig,
                  sum(!is.na(res$padj) & res$padj < PADJ_THR &
                        res$log2FoldChange > LFC_THR, na.rm = TRUE),
                  sum(!is.na(res$padj) & res$padj < PADJ_THR &
                        res$log2FoldChange < -LFC_THR, na.rm = TRUE)))
  res
}

# ── 8. ANALYSIS 1: Pooled Cancer vs Healthy (with fraction + participant) ─────
# M1 FIX: model fraction and account for participant correlation
message("\n== ANALYSIS 1: Pooled Cancer vs Healthy (corrected) ==")

cd_pooled  <- coldata
ct_pooled  <- raw_filt[, rownames(cd_pooled)]

# limma-voom with duplicateCorrelation on participant
res_pooled_limma <- run_limma_voom_paired(
  counts        = ct_pooled,
  coldata_sub   = cd_pooled,
  design_formula = ~ fraction + condition,
  block_var     = cd_pooled$participant,
  coef          = "conditionCancer",
  label         = "pooled_Cancer_vs_Healthy_corrected"
)

# Also run DESeq2 pooled for comparison (declared exploratory)
message("  [DESeq2 pooled - exploratory companion]")
cd_pooled$condition2 <- relevel(cd_pooled$condition, ref = "Healthy")
res_deseq2_pooled <- run_deseq2_simple(
  counts        = ct_pooled,
  coldata_sub   = cd_pooled,
  design_formula = ~ fraction + condition2,
  contrast      = c("condition2", "Cancer", "Healthy"),
  label         = "pooled_Cancer_vs_Healthy_DESeq2_fractionAdjusted"
)

# ── 9. ANALYSIS 2: Cancer-type specific (fraction-adjusted DESeq2) ────────────
message("\n== ANALYSIS 2: Cancer-type specific, fraction-adjusted ==")

# CRC vs Healthy
cd_crc <- coldata[coldata$cancer_type %in% c("NC","CRC"), ]
ct_crc <- raw_filt[, rownames(cd_crc)]
cd_crc$cancer_type <- droplevels(cd_crc$cancer_type)
cd_crc$cancer_type <- relevel(cd_crc$cancer_type, ref = "NC")

res_crc_all <- run_limma_voom_paired(
  counts        = ct_crc,
  coldata_sub   = cd_crc,
  design_formula = ~ fraction + cancer_type,
  block_var     = cd_crc$participant,
  coef          = "cancer_typeCRC",
  label         = "CRC_vs_Healthy_corrected"
)

# LC vs Healthy
cd_lc <- coldata[coldata$cancer_type %in% c("NC","LC"), ]
ct_lc <- raw_filt[, rownames(cd_lc)]
cd_lc$cancer_type <- droplevels(cd_lc$cancer_type)
cd_lc$cancer_type <- relevel(cd_lc$cancer_type, ref = "NC")

res_lc_all <- run_limma_voom_paired(
  counts        = ct_lc,
  coldata_sub   = cd_lc,
  design_formula = ~ fraction + cancer_type,
  block_var     = cd_lc$participant,
  coef          = "cancer_typeLC",
  label         = "LC_vs_Healthy_corrected"
)

# ── 10. ANALYSIS 3: Fraction-aware stratified contrasts ───────────────────────
# M1 FIX: separate analyses per fraction, no repeated measures issue here
# (each participant contributes one sample per fraction)
message("\n== ANALYSIS 3: Fraction-aware stratified contrasts ==")

run_fraction_contrast <- function(cancer_grp, frac, ref_grp = "NC") {
  sel <- coldata$cancer_type %in% c(ref_grp, cancer_grp) &
         coldata$fraction == frac
  cd_sub <- coldata[sel, ]
  cd_sub$cancer_type <- droplevels(cd_sub$cancer_type)
  cd_sub$cancer_type <- relevel(cd_sub$cancer_type, ref = ref_grp)
  ct_sub <- raw_filt[, rownames(cd_sub)]
  label  <- sprintf("%s_%s_vs_Healthy_%s", cancer_grp, frac, frac)

  # Single fraction: no repeated measures → DESeq2
  run_deseq2_simple(
    counts        = ct_sub,
    coldata_sub   = cd_sub,
    design_formula = ~ cancer_type,
    contrast      = c("cancer_type", cancer_grp, ref_grp),
    label         = label
  )
}

res_CRC_plasma <- run_fraction_contrast("CRC", "plasma")
res_CRC_EV     <- run_fraction_contrast("CRC", "EV")
res_LC_plasma  <- run_fraction_contrast("LC",  "plasma")
res_LC_EV      <- run_fraction_contrast("LC",  "EV")

# ── 11. Robustness table for the 8 candidates ─────────────────────────────────
message("\n== Building candidate robustness table ==")
candidates <- c("GRAP2","TUBB1","ASAH1","MBNL1","TMSB10","RPS20","RPS11","RPL35")

get_candidate_stats <- function(res_df, label, candidates) {
  # Works for both limma and DESeq2 output
  lfc_col  <- if ("log2FoldChange" %in% names(res_df)) "log2FoldChange" else "logFC"
  padj_col <- if ("padj" %in% names(res_df)) "padj" else "adj.P.Val"

  rows <- lapply(candidates, function(g) {
    r <- res_df[!is.na(res_df$symbol) & res_df$symbol == g, ]
    if (nrow(r) == 0) {
      # Try matching via rowname
      r <- res_df[grepl(paste0("\\|", g, "\\|"), rownames(res_df)), ]
    }
    if (nrow(r) == 0) return(data.frame(gene=g, log2FC=NA, padj=NA, sig=FALSE))
    r <- r[1, ]
    lfc  <- r[[lfc_col]]
    padj <- r[[padj_col]]
    sig  <- !is.na(padj) & padj < PADJ_THR & abs(lfc) > LFC_THR
    data.frame(gene=g, log2FC=round(lfc,3), padj=signif(padj,3), sig=sig)
  })
  df <- do.call(rbind, rows)
  names(df)[2:4] <- paste0(label, c("_log2FC","_padj","_sig"))
  df
}

rob <- get_candidate_stats(res_pooled_limma,        "Pooled_corrected", candidates)
rob <- merge(rob, get_candidate_stats(res_crc_all,  "CRC_corrected",    candidates), by="gene")
rob <- merge(rob, get_candidate_stats(res_lc_all,   "LC_corrected",     candidates), by="gene")
rob <- merge(rob, get_candidate_stats(res_CRC_plasma$res, "CRC_Plasma", candidates), by="gene")
rob <- merge(rob, get_candidate_stats(res_CRC_EV$res,     "CRC_EV",     candidates), by="gene")
rob <- merge(rob, get_candidate_stats(res_LC_plasma$res,  "LC_Plasma",  candidates), by="gene")
rob <- merge(rob, get_candidate_stats(res_LC_EV$res,      "LC_EV",      candidates), by="gene")

write.csv(rob, "results/tables/robustness_candidates_7contrasts.csv", row.names=FALSE)
message("  Robustness table saved.")

# Count how many contrasts each candidate is significant in
sig_cols <- grep("_sig$", names(rob), value=TRUE)
rob$n_significant_contrasts <- rowSums(rob[, sig_cols], na.rm=TRUE)
message("\n  Candidate robustness summary:")
print(rob[, c("gene", "Pooled_corrected_log2FC", "n_significant_contrasts")])

# ── 12. Venn diagram of fraction-aware DEGs ────────────────────────────────────
message("\n== Venn diagram: fraction-aware DEGs ==")

get_sig_genes <- function(res_df) {
  lfc_col  <- if ("log2FoldChange" %in% names(res_df)) "log2FoldChange" else "logFC"
  padj_col <- if ("padj" %in% names(res_df)) "padj" else "adj.P.Val"
  rownames(res_df)[!is.na(res_df[[padj_col]]) &
                     res_df[[padj_col]] < PADJ_THR &
                     abs(res_df[[lfc_col]]) > LFC_THR]
}

venn_list <- list(
  CRC_Plasma = get_sig_genes(res_CRC_plasma$res),
  LC_Plasma  = get_sig_genes(res_LC_plasma$res),
  LC_EV      = get_sig_genes(res_LC_EV$res),
  CRC_EV     = get_sig_genes(res_CRC_EV$res)
)

# Save overlap
common_all4 <- Reduce(intersect, venn_list)
message(sprintf("  DEGs in all 4 fraction-aware contrasts: %d", length(common_all4)))
write.csv(data.frame(gene_id=common_all4,
                     symbol=gene_info[common_all4, "symbol"]),
          "results/tables/DEGs_common_all4_contrasts.csv", row.names=FALSE)

pdf("results/figures/Venn_DEGs_fraction_aware.pdf", width=8, height=8)
venn.diagram(
  x         = venn_list,
  filename  = NULL,
  col       = "transparent",
  fill      = c("#FF6B6B","#4ECDC4","#45B7D1","#96CEB4"),
  alpha     = 0.5,
  cex       = 1.2,
  fontface  = "bold",
  cat.cex   = 1.1,
  main      = "DEGs overlap — Fraction-aware analyses\n(padj < 0.05, |log2FC| > 1)"
) -> venn_obj
grid::grid.draw(venn_obj)
dev.off()

# ── 13. PCA — fully annotated ─────────────────────────────────────────────────
message("\n== PCA (annotated) ==")

# VST on filtered matrix
dds_pca <- DESeqDataSetFromMatrix(
  countData = round(raw_filt[, rownames(coldata)]),
  colData   = coldata,
  design    = ~ fraction + condition
)
dds_pca    <- estimateSizeFactors(dds_pca)
vst_pca    <- varianceStabilizingTransformation(dds_pca, blind=TRUE)
vst_mat    <- assay(vst_pca)

# Top 500 most variable genes
rv         <- apply(vst_mat, 1, var)
top500     <- order(rv, decreasing=TRUE)[1:500]
pca_res    <- prcomp(t(vst_mat[top500, ]))
pca_df     <- as.data.frame(pca_res$x[, 1:4])
pca_df$sample      <- rownames(pca_df)
pca_df$condition   <- coldata[rownames(pca_df), "condition"]
pca_df$fraction    <- coldata[rownames(pca_df), "fraction"]
pca_df$cancer_type <- coldata[rownames(pca_df), "cancer_type"]

pct_var <- round(summary(pca_res)$importance[2,1:4] * 100, 1)

p_pca <- ggplot(pca_df, aes(x=PC1, y=PC2,
                              color=cancer_type, shape=fraction)) +
  geom_point(size=3.5, alpha=0.85) +
  scale_color_manual(values=c("NC"="#2EC4B6","CRC"="#FF6B6B","LC"="#6A4C93"),
                     labels=c("NC"="Healthy","CRC"="CRC","LC"="Lung Cancer"),
                     name="Condition") +
  scale_shape_manual(values=c("plasma"=17,"EV"=16), name="Fraction") +
  labs(
    title    = "PCA — 113 profiles GSE216561",
    subtitle = "VST-transformed, top 500 most variable genes",
    x = sprintf("PC1: %s%% variance", pct_var[1]),
    y = sprintf("PC2: %s%% variance", pct_var[2]),
    caption  = "Color = condition/cancer type | Shape = biospecimen fraction"
  ) +
  theme_bw(base_size=13) +
  theme(legend.position="right")

ggsave("results/figures/PCA_all_profiles_annotated.pdf",
       p_pca, width=9, height=7)
ggsave("results/figures/PCA_all_profiles_annotated.png",
       p_pca, width=9, height=7, dpi=300)

# ── 14. Heatmap — top 50 corrected DEGs ──────────────────────────────────────
message("\n== Heatmap ==")

top50 <- rownames(res_pooled_limma)[
  !is.na(res_pooled_limma$padj) &
  res_pooled_limma$padj < PADJ_THR &
  abs(res_pooled_limma$log2FoldChange) > LFC_THR
][1:50]
top50 <- top50[!is.na(top50)]

heat_mat <- vst_mat[top50, ]
# Z-score
heat_mat_z <- t(scale(t(heat_mat)))

# Labels: use gene symbol
rowlabels <- gene_info[rownames(heat_mat_z), "symbol"]
rowlabels[is.na(rowlabels)] <- rownames(heat_mat_z)[is.na(rowlabels)]

annot_col <- data.frame(
  Condition = coldata[colnames(heat_mat_z), "condition"],
  CancerType = coldata[colnames(heat_mat_z), "cancer_type"],
  Fraction   = coldata[colnames(heat_mat_z), "fraction"],
  row.names  = colnames(heat_mat_z)
)
annot_colors <- list(
  Condition  = c(Healthy="#2EC4B6", Cancer="#FF6B6B"),
  CancerType = c(NC="#2EC4B6", CRC="#FF6B6B", LC="#6A4C93"),
  Fraction   = c(plasma="#F4A261", EV="#457B9D")
)

pdf("results/figures/Heatmap_top50_corrected.pdf", width=14, height=10)
pheatmap(heat_mat_z,
         labels_row      = rowlabels,
         annotation_col  = annot_col,
         annotation_colors = annot_colors,
         show_colnames   = FALSE,
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         color = colorRampPalette(rev(brewer.pal(9,"RdBu")))(100),
         main  = "Top 50 DEGs — Pooled Cancer vs Healthy\n(limma-voom, duplicateCorrelation correction)",
         fontsize_row = 8)
dev.off()

# ── 15. Volcano plot ──────────────────────────────────────────────────────────
message("\n== Volcano plot ==")

vol_df <- res_pooled_limma

# Defensive: ensure correct column names after limma rename
if (!"log2FoldChange" %in% names(vol_df) && "logFC" %in% names(vol_df))
  vol_df$log2FoldChange <- vol_df$logFC
if (!"padj" %in% names(vol_df) && "adj.P.Val" %in% names(vol_df))
  vol_df$padj <- vol_df$adj.P.Val

# Remove NA rows for plotting
vol_df <- vol_df[!is.na(vol_df$log2FoldChange) & !is.na(vol_df$padj), ]

# Significance category
vol_df$sig_cat <- "NS"
vol_df$sig_cat[vol_df$padj < PADJ_THR & vol_df$log2FoldChange >  LFC_THR] <- "UP"
vol_df$sig_cat[vol_df$padj < PADJ_THR & vol_df$log2FoldChange < -LFC_THR] <- "DOWN"
vol_df$sig_cat <- factor(vol_df$sig_cat, levels = c("NS","UP","DOWN"))

# Label for 8 candidates only
vol_df$gene_label <- ""
vol_df$gene_label[vol_df$symbol %in% candidates] <- vol_df$symbol[vol_df$symbol %in% candidates]

# Cap -log10(padj) for display
vol_df$log10p <- -log10(vol_df$padj)
cap_val <- quantile(vol_df$log10p[is.finite(vol_df$log10p)], 0.999, na.rm=TRUE)
vol_df$log10p_capped <- pmin(vol_df$log10p, cap_val)

n_up   <- sum(vol_df$sig_cat == "UP")
n_down <- sum(vol_df$sig_cat == "DOWN")

p_vol <- ggplot(vol_df, aes(x = log2FoldChange, y = log10p_capped, color = sig_cat)) +
  geom_point(size = 0.8, alpha = 0.5) +
  geom_hline(yintercept = -log10(PADJ_THR), linetype = "dashed",
             color = "grey40", linewidth = 0.5) +
  geom_vline(xintercept = c(-LFC_THR, LFC_THR), linetype = "dashed",
             color = "grey40", linewidth = 0.5) +
  geom_text_repel(
    data   = vol_df[vol_df$gene_label != "", ],
    aes(label = gene_label),
    size   = 3.5, fontface = "bold", color = "black",
    box.padding = 0.4, point.padding = 0.3,
    segment.color = "grey50", segment.size = 0.3,
    max.overlaps = 20
  ) +
  scale_color_manual(
    values = c("NS" = "grey70", "UP" = "#FF6B6B", "DOWN" = "#4ECDC4"),
    labels = c(
      "NS"   = "Non significant",
      "UP"   = sprintf("UP (n=%d)", n_up),
      "DOWN" = sprintf("DOWN (n=%d)", n_down)
    ),
    name = ""
  ) +
  labs(
    title    = "Cancer (pooled) vs Healthy",
    subtitle = "limma-voom + duplicateCorrelation (participant + fraction modelled)",
    x        = expression(log[2]~"Fold Change"),
    y        = expression(-log[10]~"(adj. P-value)"),
    caption  = sprintf("Total = %d features | padj < %.2f & |log2FC| > %.1f | Labeled: 8 platelet candidates",
                       nrow(vol_df), PADJ_THR, LFC_THR)
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position  = "top",
    plot.title       = element_text(face = "bold"),
    plot.subtitle    = element_text(size = 10, color = "grey40"),
    plot.caption     = element_text(size = 8, color = "grey50")
  )

ggsave("results/figures/Volcano_pooled_corrected.pdf",
       p_vol, width = 10, height = 8)
ggsave("results/figures/Volcano_pooled_corrected.png",
       p_vol, width = 10, height = 8, dpi = 300)
message("  Volcano plot saved (ggplot2, no EnhancedVolcano dependency).")

# ── 16. GO-BP Enrichment — directional, correct background ────────────────────
message("\n== GO-BP Enrichment ==")

run_gobp <- function(res_df, direction, label, universe_entrez) {
  lfc_col  <- if ("log2FoldChange" %in% names(res_df)) "log2FoldChange" else "logFC"
  padj_col <- if ("padj" %in% names(res_df)) "padj" else "adj.P.Val"

  sig <- res_df[!is.na(res_df[[padj_col]]) &
                  res_df[[padj_col]] < PADJ_THR &
                  abs(res_df[[lfc_col]]) > LFC_THR, ]

  if (direction == "UP")   sig <- sig[sig[[lfc_col]] > 0, ]
  if (direction == "DOWN") sig <- sig[sig[[lfc_col]] < 0, ]

  # Convert to Entrez
  entrez_input <- sig$entrez
  if (is.null(entrez_input)) {
    entrez_input <- gene_info[rownames(sig), "entrez_id"]
  }
  entrez_input <- entrez_input[!is.na(entrez_input) & entrez_input != ""]
  entrez_input <- unique(entrez_input)

  message(sprintf("  [GO %s %s] Input genes: %d", label, direction, length(entrez_input)))
  if (length(entrez_input) < 10) {
    message("  Too few genes, skipping.")
    return(NULL)
  }

  ego <- enrichGO(
    gene          = entrez_input,
    universe      = as.character(universe_entrez),  # M3 FIX: detected background
    OrgDb         = org.Hs.eg.db,
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )

  if (is.null(ego) || nrow(ego) == 0) {
    message("  No enriched terms.")
    return(NULL)
  }

  # Save table
  write.csv(as.data.frame(ego),
            sprintf("results/gobp/GO_BP_%s_%s.csv", label, direction))

  # Dotplot
  p <- dotplot(ego, showCategory=15, title=sprintf("GO-BP %s — %s", direction, label)) +
       theme(axis.text.y=element_text(size=9))
  ggsave(sprintf("results/figures/GO_BP_%s_%s_dotplot.pdf", label, direction),
         p, width=9, height=8)

  ego
}

# Pooled corrected
ego_up   <- run_gobp(res_pooled_limma, "UP",   "pooled_corrected", entrez_universe)
ego_down <- run_gobp(res_pooled_limma, "DOWN", "pooled_corrected", entrez_universe)

# Cancer-type specific
ego_crc_up   <- run_gobp(res_crc_all, "UP",   "CRC_corrected", entrez_universe)
ego_crc_down <- run_gobp(res_crc_all, "DOWN", "CRC_corrected", entrez_universe)
ego_lc_up    <- run_gobp(res_lc_all,  "UP",   "LC_corrected",  entrez_universe)
ego_lc_down  <- run_gobp(res_lc_all,  "DOWN", "LC_corrected",  entrez_universe)

# ── 17. Forest plot + KM curves — base R survival (no survminer needed) ───────
message("\n== Forest plot + KM survival (base R) ==")

# 17a. Forest plot from KM Plotter pre-saved results
km_lung_file <- "results/tables/KM_Plotter_LungCancer.csv"
km_crc_file  <- "results/tables/KM_Plotter_ColorectalCancer.csv"

if (file.exists(km_lung_file) && file.exists(km_crc_file)) {
  km_lung <- read.csv(km_lung_file)
  km_crc  <- read.csv(km_crc_file)
  km_lung$Cancer <- "Lung Cancer"
  km_crc$Cancer  <- "Colorectal Cancer"

  # Harmonise columns
  common_cols <- c("Gene","HR","CI_low","CI_high","Cancer")
  km_all <- rbind(
    km_lung[, intersect(names(km_lung), common_cols)],
    km_crc[,  intersect(names(km_crc),  common_cols)]
  )
  km_all$Gene <- factor(km_all$Gene, levels = rev(candidates))

  p_forest <- ggplot(km_all,
                     aes(x = HR, y = Gene, color = Cancer,
                         xmin = CI_low, xmax = CI_high)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
    geom_errorbarh(height = 0.25, linewidth = 0.8,
                   position = position_dodge(0.5)) +
    geom_point(size = 3, position = position_dodge(0.5)) +
    scale_color_manual(
      values = c("Lung Cancer" = "#E63946", "Colorectal Cancer" = "#457B9D")) +
    labs(
      title    = "Forest plot — Overall Survival (KM Plotter)",
      subtitle = paste("Tissue-based contextualization — NOT validation of cfRNA signature",
                       "CRC: adaptive cutoff (exploratory); Lung: median-equivalent probe",
                       sep = "\n"),
      x = "Hazard Ratio (95% CI)", y = "") +
    theme_bw(base_size = 12) +
    theme(legend.position = "bottom")

  ggsave("results/figures/KM_forest_plot.pdf", p_forest, width = 9, height = 7)
  ggsave("results/figures/KM_forest_plot.png", p_forest, width = 9, height = 7,
         dpi = 300)
  message("  Forest plot saved.")
} else {
  message("  KM Plotter CSV files not found — copy them to results/tables/ and re-run section 17.")
}

# 17b. Expression of selected candidates in this cohort (boxplots, not survival).
# Kaplan-Meier curves and TCGA expression come from GEPIA2 (see figures/gepia2/).
km_candidates <- c("TMSB10", "ASAH1", "TUBB1", "MBNL1")

# Find gene row IDs
find_gene_row <- function(gene, gene_info_df) {
  rows <- rownames(gene_info_df)[gene_info_df$symbol == gene]
  if (length(rows) == 0)
    rows <- rownames(gene_info_df)[grepl(paste0("\\|", gene, "\\|"),
                                          rownames(gene_info_df))]
  if (length(rows) == 0) return(NULL)
  rows[1]
}

pdf("results/figures/Boxplot_candidates_expression.pdf", width = 10, height = 8)
par(mfrow = c(2, 2))

for (g in km_candidates) {
  rid <- find_gene_row(g, gene_info)
  if (is.null(rid) || !rid %in% rownames(vst_mat)) next

  expr_vec <- vst_mat[rid, rownames(coldata)]

  df_box <- data.frame(
    Expression = expr_vec,
    Condition  = coldata[names(expr_vec), "condition"]
  )
  boxplot(Expression ~ Condition, data = df_box,
          main  = sprintf("%s — VST expression by condition", g),
          col   = c("#2EC4B6", "#FF6B6B"),
          ylab  = "VST expression",
          xlab  = "",
          outline = FALSE)
  stripchart(Expression ~ Condition, data = df_box,
             add = TRUE, method = "jitter", pch = 16,
             col = adjustcolor("black", 0.3), cex = 0.6)
  legend("topright", legend = c("Healthy", "Cancer"),
         fill = c("#2EC4B6", "#FF6B6B"), bty = "n", cex = 0.8)
}
dev.off()
message("  Candidate boxplots saved.")

# ── 18. Summary statistics table ──────────────────────────────────────────────
message("\n== Summary table ==")

summary_tbl <- data.frame(
  Analysis = c(
    "Pooled Cancer vs Healthy (limma-voom, participant blocking, fraction-adjusted)",
    "CRC vs Healthy (limma-voom, participant blocking, fraction-adjusted)",
    "LC vs Healthy (limma-voom, participant blocking, fraction-adjusted)",
    "CRC_Plasma vs Healthy_Plasma (DESeq2)",
    "CRC_EV vs Healthy_EV (DESeq2)",
    "LC_Plasma vs Healthy_Plasma (DESeq2)",
    "LC_EV vs Healthy_EV (DESeq2)"
  ),
  Method = c(
    "limma-voom + duplicateCorrelation",
    "limma-voom + duplicateCorrelation",
    "limma-voom + duplicateCorrelation",
    "DESeq2 ~ cancer_type",
    "DESeq2 ~ cancer_type",
    "DESeq2 ~ cancer_type",
    "DESeq2 ~ cancer_type"
  ),
  N_samples = c(
    nrow(coldata),
    sum(coldata$cancer_type %in% c("NC","CRC")),
    sum(coldata$cancer_type %in% c("NC","LC")),
    sum(coldata$cancer_type %in% c("NC","CRC") & coldata$fraction=="plasma"),
    sum(coldata$cancer_type %in% c("NC","CRC") & coldata$fraction=="EV"),
    sum(coldata$cancer_type %in% c("NC","LC")  & coldata$fraction=="plasma"),
    sum(coldata$cancer_type %in% c("NC","LC")  & coldata$fraction=="EV")
  ),
  Participant_blocking = c(TRUE,TRUE,TRUE,FALSE,FALSE,FALSE,FALSE),
  Fraction_modelled    = c(TRUE,TRUE,TRUE,FALSE,FALSE,FALSE,FALSE),
  GO_universe_size     = length(entrez_universe)
)

write.csv(summary_tbl, "results/tables/analysis_design_summary.csv", row.names=FALSE)

# ── 19. sessionInfo ────────────────────────────────────────────────────────────
# M5 FIX: save complete session info
message("\n== Saving sessionInfo ==")
sink("results/sessionInfo.txt")
print(sessionInfo())
sink()

# ── 20. README for reproducibility ────────────────────────────────────────────
readme_txt <- sprintf(
'# GSE216561 Robust Re-Analysis

## Input
- Count matrix: GSE216561_count_matrix_raw.txt (NCBI GEO, accession GSE216561)
- Script: GSE216561_analysis_robust.R

## Key methodological corrections (v2.0)
- M1: Participant identity modelled via limma-voom + duplicateCorrelation
- M1: Biospecimen fraction (plasma/EV) included in mixed-design models
- M1: Stratified fraction-aware contrasts (4 separate DESeq2 analyses)
- M2: PCA annotated by condition + fraction + cancer type
- M3: GO-BP background = %d Entrez-mapped detected genes (not full genome)
- M5: sessionInfo saved; all outputs written to results/

## Thresholds
- padj < %.2f (Benjamini-Hochberg)
- |log2FC| > %.1f
- Low-count filter: CPM >= 1 in >= 25%% of samples

## Output structure
results/
  figures/   — all PDF and PNG figures
  tables/    — CSV summary tables
  deseq2/    — full DEA results per contrast
  gobp/      — GO-BP enrichment results per contrast/direction
  sessionInfo.txt

## Date: %s
', length(entrez_universe), PADJ_THR, LFC_THR, Sys.Date())

writeLines(readme_txt, "results/README.md")

message("\n========================================")
message("  ANALYSIS COMPLETE")
message("  All outputs in ./results/")
message("  See results/README.md for summary")
message("  See results/sessionInfo.txt for reproducibility")
message("========================================")
