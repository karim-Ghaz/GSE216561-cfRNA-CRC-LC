# ============================================================
# Pipeline d'enrichissement GO + KEGG (clusterProfiler)
# Donnees : limma_pooled_Cancer_vs_Healthy_corrected.csv
# Sortie : figures PNG (600 dpi) + SVG, tableaux CSV/Excel
# ============================================================

# ----------------------------------------------------------
# 0. Installation (a faire UNE SEULE FOIS)
# ----------------------------------------------------------
# if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "enrichplot",
#                        "DOSE", "AnnotationDbi"))
# install.packages(c("tidyverse", "ggsci", "svglite", "openxlsx"))

# ----------------------------------------------------------
# 1. Charger les librairies
# ----------------------------------------------------------
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(DOSE)
library(AnnotationDbi)

# Remplacer tidyverse par ses composants nécessaires
library(dplyr)
library(ggplot2)

library(ggsci)
library(svglite)
library(openxlsx)

# ----------------------------------------------------------
# 2. Parametres
# ----------------------------------------------------------
fichier <- "results/deseq2/limma_pooled_Cancer_vs_Healthy_corrected.csv"
seuil_padj   <- 0.05
seuil_log2FC <- 1          # |log2FC| > 1
p_cutoff     <- 0.05     # cutoff pour plots
q_cutoff     <- 0.05
dir.create("results_enrichissement", showWarnings = FALSE)
dir.create("results_enrichissement/GO",  showWarnings = FALSE)
dir.create("results_enrichissement/KEGG", showWarnings = FALSE)

# Fonction d'export PNG + SVG en 600 dpi
save_plot <- function(plot, name, width = 8, height = 7) {
  ggsave(paste0(name, ".png"), plot, width = width, height = height, dpi = 600)
  ggsave(paste0(name, ".svg"), plot, width = width, height = height, device = svglite)
  cat("Sauvegarde :", name, "\n")
}


# ----------------------------------------------------------
# 3. Lire les donnees et preparer les genes
# ----------------------------------------------------------

df <- read.csv(
  fichier,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Renommer la premiere colonne (entete vide)
names(df)[1] <- "gene_annotation"

# Extraire les identifiants Ensembl
# Exemple : ENSG00000100351.17|6188|GRAP2|protein_coding

df$ensembl <- sub(
  "\\|.*$",
  "",
  as.character(df$gene_annotation)
)

# Retirer la version Ensembl
# Exemple : ENSG00000100351.17 -> ENSG00000100351

df$ensembl <- sub("\\..*$", "", df$ensembl)

# Exclure les identifiants qui ne sont pas des ENSG
df$ensembl[
  !grepl("^ENSG[0-9]+$", df$ensembl)
] <- NA_character_

# Conserver l'ancienne colonne pour traçabilite
df$entrez_original <- df$entrez

# Conversion Ensembl -> Entrez avec org.Hs.eg.db
ens_keys <- unique(na.omit(df$ensembl))

ens2entrez <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = ens_keys,
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "asNA"
)

# Ajouter les vrais identifiants Entrez
df$entrez <- unname(ens2entrez[df$ensembl])

# Conversion des variables numeriques
df$padj <- as.numeric(df$padj)
df$log2FoldChange <- as.numeric(df$log2FoldChange)
df$entrez <- as.character(df$entrez)

# Afficher les statistiques de correspondance
cat("Nombre total de lignes :", nrow(df), "\n")
cat("Genes avec Entrez ID valide :",
    sum(!is.na(df$entrez)), "\n")

cat("Identifiants Entrez uniques :",
    length(unique(na.omit(df$entrez))), "\n")

# Sauvegarder les genes non mappes
unmapped <- df[is.na(df$entrez),
               c("gene_annotation", "symbol", "biotype")]

write.csv(
  unmapped,
  "results_enrichissement/genes_non_mappes.csv",
  row.names = FALSE
)

# Garder uniquement les genes correctement identifies
df <- df %>%
  filter(
    !is.na(padj),
    is.finite(padj),
    is.finite(log2FoldChange),
    !is.na(entrez),
    entrez != ""
  )

# En cas de plusieurs lignes pour un meme Entrez ID,
# conserver celle ayant le padj le plus faible
df <- df %>%
  arrange(padj) %>%
  distinct(entrez, .keep_all = TRUE)

# Genes differentiellement exprimes
deg <- df %>%
  filter(
    padj < seuil_padj,
    abs(log2FoldChange) > seuil_log2FC
  )

genes_up <- unique(
  deg$entrez[deg$log2FoldChange > 0]
)

genes_down <- unique(
  deg$entrez[deg$log2FoldChange < 0]
)

genes_all <- unique(deg$entrez)

# Univers de fond
background <- unique(df$entrez)

# Liste classee pour GSEA
geneList <- df$log2FoldChange
names(geneList) <- df$entrez

geneList <- sort(geneList, decreasing = TRUE)

cat("Total genes dans l'univers :",
    length(background), "\n")

cat("Genes UP :", length(genes_up), "\n")
cat("Genes DOWN :", length(genes_down), "\n")
cat("Genes ALL :", length(genes_all), "\n")


# ----------------------------------------------------------
# 4. ORA : enrichissement GO (BP, CC, MF)
# ----------------------------------------------------------
run_go <- function(genes, label) {
  for (ont in c("BP", "CC", "MF")) {
    ego <- enrichGO(gene          = genes,
                    universe      = background,
                    OrgDb         = org.Hs.eg.db,
                    keyType       = "ENTREZID",
                    ont           = ont,
                    pAdjustMethod = "BH",
                    pvalueCutoff  = p_cutoff,
                    qvalueCutoff  = q_cutoff,
                    readable      = TRUE)   # convertit Entrez -> Symbol

    if (is.null(ego) || nrow(as.data.frame(ego)) == 0) next

    # Tableau complet
    write.csv(as.data.frame(ego),
              paste0("results_enrichissement/GO/GO_", ont, "_", label, ".csv"),
              row.names = FALSE)

    # 1. Dotplot (le plus informatif)
    p1 <- dotplot(ego, showCategory = 20, font.size = 10) +
          scale_color_viridis_c() +
          ggtitle(paste("GO", ont, "-", label)) +
          theme(plot.title = element_text(face = "bold", hjust = 0.5))
    save_plot(p1, paste0("results_enrichissement/GO/dotplot_GO_", ont, "_", label))

    # 2. Barplot
    p2 <- barplot(ego, showCategory = 20, font.size = 10) +
          ggtitle(paste("GO", ont, "-", label))
    save_plot(p2, paste0("results_enrichissement/GO/barplot_GO_", ont, "_", label))

    # 3. Enrichment map (reseau de termes)
    p3 <- emapplot(
      pairwise_termsim(ego),
      showCategory = 30
    ) +
      ggtitle(paste("GO", ont, "-", label))
    save_plot(p3, paste0("results_enrichissement/GO/emapplot_GO_", ont, "_", label),
              width = 10, height = 9)

    # 4. Upsetplot (categories partagees)
    save_plot(upsetplot(ego), paste0("results_enrichissement/GO/upset_GO_", ont, "_", label),
              width = 9, height = 5)
  }
}

run_go(genes_up,   "UP")
run_go(genes_down, "DOWN")
run_go(genes_all,  "ALL")

# ----------------------------------------------------------
# 5. ORA : enrichissement KEGG
# ----------------------------------------------------------
run_kegg <- function(genes, label) {
  ekk <- enrichKEGG(gene          = genes,
                    universe      = background,
                    organism      = "hsa",
                    pAdjustMethod = "BH",
                    pvalueCutoff  = p_cutoff,
                    qvalueCutoff  = q_cutoff)

  if (is.null(ekk) || nrow(as.data.frame(ekk)) == 0) return(NULL)

  ekk <- setReadable(ekk, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

  write.csv(as.data.frame(ekk),
            paste0("results_enrichissement/KEGG/KEGG_", label, ".csv"),
            row.names = FALSE)

  p1 <- dotplot(ekk, showCategory = 20) +
        scale_color_viridis_c() +
        ggtitle(paste("KEGG -", label)) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5))
  save_plot(p1, paste0("results_enrichissement/KEGG/dotplot_KEGG_", label))

  p2 <- barplot(ekk, showCategory = 20) +
        ggtitle(paste("KEGG -", label))
  save_plot(p2, paste0("results_enrichissement/KEGG/barplot_KEGG_", label))

  p3 <- emapplot(pairwise_termsim(ekk), showCategory = 30) +
        ggtitle(paste("KEGG -", label))
  save_plot(p3, paste0("results_enrichissement/KEGG/emapplot_KEGG_", label),
            width = 10, height = 9)

  # 4. Pathview-like : heatmap des categories
  p4 <- heatplot(ekk, showCategory = 20) +
        ggtitle(paste("KEGG -", label))
  save_plot(p4, paste0("results_enrichissement/KEGG/heatplot_KEGG_", label),
            width = 11, height = 7)

  return(ekk)
}

run_kegg(genes_up,   "UP")
run_kegg(genes_down, "DOWN")
run_kegg(genes_all,  "ALL")

# ----------------------------------------------------------
# 6. GSEA (optionnel mais recommande : utilise TOUS les genes)
#    Souvent plus robuste que l'ORA quand on a beaucoup de DE genes
# ----------------------------------------------------------
dir.create("results_enrichissement/GSEA", showWarnings = FALSE)
# Execution sequentielle pour eviter les problemes
# de parallelisation et de serialisation

BiocParallel::register(
  BiocParallel::SerialParam(),
  default = TRUE
)

# Reproductibilite
set.seed(123)

# GSEA GO
gse_go <- gseGO(
  geneList      = geneList,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = p_cutoff,
  minGSSize     = 10,
  maxGSSize     = 500,
  eps           = 0,
  verbose       = FALSE
)

if (!is.null(gse_go) && nrow(as.data.frame(gse_go)) > 0) {
  gse_go <- setReadable(gse_go, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  write.csv(as.data.frame(gse_go),
            "results_enrichissement/GSEA/GSEA_GO_BP.csv", row.names = FALSE)

  p <- dotplot(gse_go, showCategory = 20, split = ".sign") +
       facet_grid(. ~ .sign) +
       scale_color_viridis_c() +
       ggtitle("GSEA GO Biological Process")
  save_plot(p, "results_enrichissement/GSEA/dotplot_GSEA_GO", width = 9, height = 8)

  # Ridgeplot
  save_plot(ridgeplot(gse_go, showCategory = 20),
            "results_enrichissement/GSEA/ridgeplot_GSEA_GO", width = 9, height = 8)
}

# GSEA KEGG
gse_kk <- gseKEGG(
  geneList      = geneList,
  organism      = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff  = p_cutoff,
  minGSSize     = 10,
  maxGSSize     = 500,
  eps           = 0,
  verbose       = FALSE
)

if (!is.null(gse_kk) && nrow(as.data.frame(gse_kk)) > 0) {
  gse_kk <- setReadable(gse_kk, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
  write.csv(as.data.frame(gse_kk),
            "results_enrichissement/GSEA/GSEA_KEGG.csv", row.names = FALSE)

  p <- dotplot(gse_kk, showCategory = 20, split = ".sign") +
       facet_grid(. ~ .sign) +
       scale_color_viridis_c() +
       ggtitle("GSEA KEGG")
  save_plot(p, "results_enrichissement/GSEA/dotplot_GSEA_KEGG", width = 9, height = 8)
}

cat("\n=== TERMINE ===\n")
cat("Tout est dans le dossier 'results_enrichissement/'\n")
