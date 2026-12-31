# Plasma and EV transcriptomes in colorectal and lung cancer (GSE216561)

In silico re-analysis of plasma and extracellular vesicle (EV) RNA profiles, looking for candidate links to platelet biology.

**Authors:** Zineb Ourradi, Karim Ghazouani et al.

## Repository layout

    data/     raw count matrix (gzip), from NCBI GEO GSE216561
    R/        01_differential_expression.R, 02_enrichment_GO_KEGG.R
    figures/  gepia2/ : TCGA expression and Kaplan-Meier figures (GEPIA2)
    results/  created by the scripts

## Run (from the repository root)

```r
install.packages(c("ggsci", "svglite", "openxlsx"))
BiocManager::install(c("enrichplot", "DOSE", "BiocParallel"))
source("R/01_differential_expression.R")   # installs its own packages
source("R/02_enrichment_GO_KEGG.R")        # needs internet access for KEGG
```

## Methods

- Filtering: CPM >= 1 in at least 25% of samples.
- Mixed plasma + EV contrasts: limma-voom with `duplicateCorrelation` (participant), adjusted for fraction.
- Single-fraction contrasts: DESeq2.
- Significance: adjusted p < 0.05 and |log2FC| > 1.
- Enrichment: GO and KEGG (ORA and GSEA) with clusterProfiler; background = detected genes.
- Candidates: GRAP2, TUBB1, ASAH1, MBNL1, TMSB10, RPS20, RPS11, RPL35.
- TCGA expression and survival: GEPIA2. These are tissue data, used for context, not validation of the cfRNA signature.
