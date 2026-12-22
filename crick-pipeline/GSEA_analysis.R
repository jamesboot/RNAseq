# Purpose: Run GSEA on every comparison from the Crick RNA-seq pipeline
# Inputs:  results/latest/*.xlsx and .gmt files in the working directory
# Outputs: a CSV and two PDFs in custom_outs/ for each comparison and gene set file

# Load packages. jbtools: https://github.com/jamesboot/jbtools
library(ggplot2)
library(readxl)
library(fgsea)
library(jbtools)

# Locate excel files
infile <- list.files('results/latest', pattern = '*.xlsx', full.names = T)

# Load comparison results
comparisons <- list(
  Mono_ET_v_HD = read_xlsx(infile, sheet = 'C1.ET_MSC - HD_MSC|Mono-culture'),
  Coculture_ET_v_HD = read_xlsx(infile, sheet = 'A'),
  HD_Coculture_v_Mono = read_xlsx(infile, sheet = 'B'),
  ET_Coculture_v_Mono = read_xlsx(infile, sheet = 'C')
)

# Locate GMT files
gmtfile <- list.files('.', pattern = '*.gmt', full.names = T)
gmtNames <- gsub('./', '', gsub('.gmt', '', gmtfile))

# Load GMT
gmt <- lapply(gmtfile, gmtPathways)
names(gmt) <- gmtNames

outdir <- 'custom_outs'
dir.create(outdir, showWarnings = FALSE)

# Run through all comparisons and gmt files
results <- list()
for (x in names(comparisons)) {
  for (pathSet in names(gmt)) {
    message('Running ', pathSet, ' on ', x)
    name <- paste0(x, '_', pathSet)
    res <- run_gsea(comparisons[[x]], gmt[[pathSet]], min_size = 10, max_size = 250)
    results[[name]] <- res
    if (nrow(res) == 0) next

    write_gsea(res, file.path(outdir, paste0(name, '.csv')))
    ggsave(file.path(outdir, paste0(name, '.pdf')),
           plot_gsea_table(res, comparisons[[x]], gmt[[pathSet]]), height = 5, width = 15)
    ggsave(file.path(outdir, paste0(name, '_bubble.pdf')), plot_gsea(res), height = 10, width = 15)
  }
}
