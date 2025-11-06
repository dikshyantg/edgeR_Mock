#!/usr/bin/env Rscript

# ------------------------------------------------------------
# edgeR differential expression analysis (pipeline-friendly)
# ------------------------------------------------------------
suppressPackageStartupMessages({
  library(optparse)
  library(edgeR)
  library(dplyr)
  library(openxlsx)
})

# ---- 0. CLI args ----------------------------------------------------
option_list <- list(
  make_option(c("-c", "--counts"), type = "character", help = "countTable.txt", metavar = "file"),
  make_option(c("-d", "--design"), type = "character", help = "countTable.design.txt", metavar = "file"),
  make_option(c("-o", "--outdir"), type = "character", default = "results", help = "output directory [default %default]"),
  make_option(c("--logfc"), type = "double", default = 1, help = "logFC cutoff for plots"),
  make_option(c("--fdr"), type = "double", default = 0.01, help = "FDR cutoff for plots")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$counts) || is.null(opt$design)) {
  stop("You must provide --counts and --design", call. = FALSE)
}

counts_file <- opt$counts
design_file <- opt$design
outdir      <- opt$outdir
logfc_cut   <- opt$logfc
fdr_cut     <- opt$fdr

if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

# ---- Helper function to get current script path ---------------------
get_script_dir <- function() {
  cmdArgs <- commandArgs(trailingOnly = FALSE)
  fileArg <- "--file="
  scriptPath <- sub(fileArg, "", cmdArgs[grep(fileArg, cmdArgs)])
  if (length(scriptPath) == 0) return(".")
  return(dirname(normalizePath(scriptPath)))
}

script_dir <- get_script_dir()

# ---- 1. Source helper scripts ---------------------------------------
source(file.path(script_dir, "dge_qc.R"))
source(file.path(script_dir, "dge_visualization.R"))
# ---- 2. load data ---------------------------------------------------
pre_counts <- read.delim(counts_file, row.names = 1, check.names = FALSE)
design.tab <- read.delim(design_file, check.names = FALSE)

# sanity
stopifnot(all(c("SampleID", "SampleGroup") %in% colnames(design.tab)))
stopifnot(all(design.tab$SampleID %in% colnames(pre_counts)))

# split counts and annot
counts <- pre_counts[, design.tab$SampleID, drop = FALSE]
annot  <- pre_counts[, c("SYMBOL", "TYPE"), drop = FALSE]
group  <- factor(design.tab$SampleGroup)

# ---- 3. make DGEList ------------------------------------------------
y <- DGEList(counts = counts, group = group)

# ---- 4. QC BEFORE filtering -----------------------------------------
qc_pre <- dge_basic_qc(
  y,
  design.tab = design.tab,
  group = group,
  do_filter_preview = TRUE,
  outfile = file.path(outdir, "QC_edgeR_pre.pdf")
)

# ---- 5. filter + normalize ------------------------------------------
y <- y[qc_pre$keep_vector, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)   # TMM by default

# ---- 6. correlation QC ----------------------------------------------
dge_corr_qc(
  y,
  design.tab = design.tab,
  group = group,
  outfile = file.path(outdir, "QC_edgeR_cor.pdf"),
  cor_threshold = 0.85
)

# ---- 7. model, dispersion, test -------------------------------------
design <- model.matrix(~ group)
y      <- estimateDisp(y, design)

fit <- glmQLFit(y, design)
lrt <- glmQLFTest(fit, coef = 2)

# ---- 8. post-dispersion QC ------------------------------------------
dge_postdisp_qc(
  y,
  lrt = lrt,
  outfile = file.path(outdir, "QC_edgeR_post.pdf")
)

# ---- 9. DE results ---------------------------------------------------
results <- topTags(lrt, n = Inf)$table  # has logFC, logCPM, F, PValue, FDR

# merge with annot using rownames
merged_df <- merge(
  annot,
  results,
  by = "row.names",
  all.y = TRUE
)
#colnames(merged_df)[1] <- "gene_id"

# write full table
write.table(
  merged_df,
  file = file.path(outdir, "edgeR_results_merged.txt"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ---- 10. heatmap (ggplot version) -----------------------------------
plot_de_heatmap_from_merged(
  y          = y,
  merged_df  = merged_df,
  design.tab = design.tab,
  logFC_cutoff = logfc_cut,
  fdr_cutoff   = fdr_cut,
  top_n        = 50,
  outfile      = file.path(outdir, "DE_heatmap_from_merged.png")
)


# ---- 11. top 10 tables into Excel -----------------------------------
colnames(merged_df)[1] <- "gene_id"
top10_logFC <- merged_df %>%
  arrange(desc(abs(logFC))) %>%
  head(10)

top10_fdr_0.05 <- merged_df %>%
  filter(FDR < 0.05) %>%
  arrange(FDR) %>%
  head(10)

top10_fdr_0.01 <- merged_df %>%
  filter(FDR < 0.01) %>%
  arrange(FDR) %>%
  head(10)

wb <- createWorkbook()
addWorksheet(wb, "Top10_logFC");     writeData(wb, "Top10_logFC", top10_logFC)
addWorksheet(wb, "Top10_FDR_0.05");  writeData(wb, "Top10_FDR_0.05", top10_fdr_0.05)
addWorksheet(wb, "Top10_FDR_0.01");  writeData(wb, "Top10_FDR_0.01", top10_fdr_0.01)

saveWorkbook(wb, file.path(outdir, "edgeR_top10_results_merged.xlsx"), overwrite = TRUE)

cat("✅ edgeR run finished. Outputs in:", outdir, "\n")


# Capture and save session info
#For knowing session
#sink("sessionInfo.txt")
#sessionInfo()
#sink()