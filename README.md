# RNAseq

Example scripts for bulk RNA-seq analysis. Copy one into a project and change the paths and comparisons at the top.

Reusable functions live in [`jbtools`](https://github.com/jamesboot/jbtools), which is private for now.

| Script | What it does |
|---|---|
| `edgeR_DGE.R` | Differential expression with edgeR |
| `homebrew_DGE.R` | A home-made differential expression method, compared with edgeR |
| `fgsea.R` | Pathway analysis with fgsea |

**After the Crick RNA-seq pipeline: `crick-pipeline/`**

| Script | What it does |
|---|---|
| `GSEA_analysis.R` | GSEA on every comparison; needs `jbtools` |
| `extract_count_mats.R` | Saves count matrices from the DESeq2 object or text output |
| `extractPCA.R` | Function: gets PCA scores and metadata from the DESeq2 object |
| `heatmaps.R`, `MAplots.R`, `NetworkPlots.R` | Plots |

**Other folders**

| Folder | What it holds |
|---|---|
| `nichenet/` | NicheNet on bulk data. `geneSelection.R` and `performBulkNicheNet.R` are functions used by the other two |
| `custom-scripts/` | Plots made for single projects, and `find_fastqs.sh` |
| `nf-core-test/` | First test of nf-core/rnaseq |

The functions `runGSEA`, `full_DE_Table` and `geneExpressionLookup` are now `run_gsea()`, `write_pipeline_workbooks()` and `plot_gene_expression()` in `jbtools`. The old versions and the QMUL job scripts are in the git history.
