# dge_qc_2.R
suppressPackageStartupMessages({
  library(edgeR)
})

# 1. PRE QC -----------------------------------------------------------
# run right after:
# y <- DGEList(...)
# y <- y[filterByExpr(...)]  <-- we will *optionally* do this inside
dge_basic_qc <- function(y,
                         design.tab = NULL,
                         group = NULL,
                         do_filter_preview = TRUE,
                         outfile = "QC_edgeR_pre.png") {
  
  # figure out labels
  if (!is.null(design.tab) && "SampleID" %in% colnames(design.tab)) {
    labels <- design.tab$SampleID
  } else {
    labels <- rownames(y$samples)
  }
  
  # figure out group
  if (is.null(group)) {
    if (!is.null(y$samples$group)) {
      group <- y$samples$group
    } else {
      group <- factor(rep("all", nrow(y$samples)))
    }
  }
  
  # preview filtering
  if (do_filter_preview) {
    keep_vec <- filterByExpr(y, group = group)
    n_total  <- nrow(y)
    n_keep   <- sum(keep_vec)
    n_drop   <- n_total - n_keep
  } else {
    keep_vec <- NULL
    n_total  <- nrow(y)
    n_keep   <- NA
    n_drop   <- NA
  }
  
  pdf(outfile, width = 6, height = 7)
  
  ## (1) Library sizes
  par(mar = c(6, 4, 4, 1))
  barplot(y$samples$lib.size / 1e6,
          names = labels,
          las = 2,
          ylab = "Library size (millions)",
          main = "Library sizes per sample",
          col = "grey80", border = NA)
  
  ## (2) MDS
  labels_short = gsub("^SAMN", "", labels)

  plotMDS(y,
          labels = labels_short,
          col = as.numeric(group),
          cex = 0.5,
          main = "MDS plot")
  legend("topright",
         legend = levels(group),
         col = 1:length(levels(group)),
         pch = 16,
         cex = 0.8)
  
  ## (3) gene filtering preview
  if (do_filter_preview) {
    par(mar = c(5, 4, 4, 1))
    barplot(
      c(`Before filter` = n_total,
        `Kept (filterByExpr)` = n_keep),
      col = c("grey70", "steelblue"),
      main = "Gene filtering (edgeR::filterByExpr)",
      ylab = "Number of genes"
    )
    
    # also text page
    plot.new()
    title("Gene filtering summary")
    text(0.02, 0.9, sprintf("Total genes: %d", n_total), adj = 0)
    text(0.02, 0.8, sprintf("Kept by filterByExpr: %d", n_keep), adj = 0)
    text(0.02, 0.7, sprintf("Dropped: %d", n_drop), adj = 0)
    text(0.02, 0.55, "Note: filtering uses library sizes + group sizes.", adj = 0, cex = 0.8)
  }
  
  dev.off()
  
  invisible(list(
    total_genes = n_total,
    kept_genes = n_keep,
    dropped_genes = n_drop,
    keep_vector = keep_vec
  ))
}

# 2. POST QC ----------------------------------------------------------
dge_postdisp_qc <- function(y,
                            lrt = NULL,
                            outfile = "QC_edgeR_post.png") {
  
  pdf(outfile, width = 6, height = 6)
  
  # BCV
  plotBCV(y, main = "Biological coefficient of variation")
  
  # MD plot if available
  if (!is.null(lrt)) {
    plotMD(lrt,
           status = edgeR::decideTestsDGE(lrt),
           main = "MD plot",
           xlab = "Average expression",
           ylab = "logFC")
    abline(h = 0, col = "grey")
  }
  
  dev.off()
}

# 3. CORRELATION QC ---------------------------------------------------
dge_corr_qc <- function(y,
                        design.tab = NULL,
                        group = NULL,
                        outfile = "QC_edgeR_cor.png",
                        cor_threshold = 0.85) {
  
  lcpm <- cpm(y, log = TRUE)
  cor_mat <- cor(lcpm)
  
  # labels
  if (!is.null(design.tab) && "SampleID" %in% colnames(design.tab)) {
    labels <- design.tab$SampleID
  } else {
    labels <- colnames(lcpm)
  }
  # Shorten sample IDs by removing "SAMN" prefix if present
  labels_short <- gsub("^SAMN", "", labels)
  # group
  if (is.null(group)) {
    if (!is.null(y$samples$group)) {
      group <- y$samples$group
    } else {
      group <- factor(rep("all", ncol(lcpm)))
    }
  }
  
  # within-group avg corr
  avg_cor_within <- sapply(seq_along(labels), function(i) {
    this_group <- group[i]
    same_grp_idx <- which(group == this_group)
    
    if (length(same_grp_idx) <= 1) return(NA_real_)
    
    others <- same_grp_idx[same_grp_idx != i]
    mean(cor_mat[i, others], na.rm = TRUE)
  })
  names(avg_cor_within) <- labels
  
  low_corr <- names(avg_cor_within)[!is.na(avg_cor_within) & avg_cor_within < cor_threshold]
  
  pdf(outfile, width = 6, height = 6)
  
  par(mar = c(5, 5, 4, 2))
  heatmap(cor_mat,
          symm = TRUE,
          main = "Sample correlation (log-CPM)",
          labRow = labels_short,
          labCol = labels_short,
          cexRow = 0.7,
          cexCol = 0.7)
  
  # page with numbers
  par(mar = c(1, 1, 1, 1))
  plot.new()
  title("Within-group correlations")
  y_pos <- 0.9
  text(0.02, y_pos, sprintf("Threshold: %.2f", cor_threshold), adj = 0)
  y_pos <- y_pos - 0.08
  for (i in seq_along(labels)) {
    val <- avg_cor_within[i]
    g   <- as.character(group[i])
    if (is.na(val)) {
      txt <- sprintf("%s (%s): NA", labels[i], g)
      col <- "black"
    } else {
      txt <- sprintf("%s (%s): %.3f", labels[i], g, val)
      col <- if (val < cor_threshold) "red" else "black"
    }
    text(0.02, y_pos, txt, adj = 0, col = col)
    y_pos <- y_pos - 0.055
  }
  
  # flagged
  plot.new()
  title("Flagged (low within-group corr)")
  if (length(low_corr) == 0) {
    text(0.02, 0.9, "None flagged", adj = 0, col = "darkgreen")
  } else {
    text(0.02, 0.9, "Samples below threshold:", adj = 0, col = "red")
    for (i in seq_along(low_corr)) {
      text(0.02, 0.9 - 0.07*i, low_corr[i], adj = 0, col = "red")
    }
  }
  
  dev.off()
  
  invisible(list(
    cor_matrix = cor_mat,
    avg_cor_within = avg_cor_within,
    low_corr = low_corr
  ))
}
