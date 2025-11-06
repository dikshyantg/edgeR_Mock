plot_de_heatmap_from_merged <- function(y,
                                        merged_df,
                                        design.tab = NULL,
                                        logFC_cutoff = 1,
                                        fdr_cutoff = 0.01,
                                        top_n = 50,
                                        outfile = "DE_heatmap.png") {
  library(ggplot2)
  library(reshape2)
  
  # 1. filter DE genes using your merged_df columns
  de_df <- merged_df[
    !is.na(merged_df$FDR) &
      merged_df$FDR <= fdr_cutoff &
      abs(merged_df$logFC) >= logFC_cutoff,
  ]
  
  if (nrow(de_df) == 0) {
    message("No genes passed the DE filter.")
    return(invisible(NULL))
  }
  
  # 2. order by FDR, then by |logFC|, and cap
  de_df <- de_df[order(de_df$FDR, -abs(de_df$logFC)), ]
  if (!is.null(top_n) && nrow(de_df) > top_n) {
    de_df <- de_df[seq_len(top_n), ]
  }
  
  # we now have a DE table with columns:
  # Row.names (id used in merge)
  # SYMBOL     (nice gene name)
  # TYPE       (annotation)
  # logFC, FDR, ...
  
  # 3. expression matrix
  lcpm <- edgeR::cpm(y, log = TRUE)
  expr_genes <- rownames(lcpm)   # this is what we can actually plot
  
  # 4. match merged_df rows to expression rows
  #    use Row.names to match to lcpm rownames
  de_ids <- de_df$Row.names
  common_ids <- intersect(de_ids, expr_genes)
  
  if (length(common_ids) == 0) {
    message("Filtered DE genes do not exist in the expression matrix (maybe filtered out earlier).")
    return(invisible(NULL))
  }
  
  # keep only those DE rows that actually have expression
  de_df <- de_df[match(common_ids, de_df$Row.names), ]
  
  # 5. subset expression
  lcpm_sub <- lcpm[common_ids, , drop = FALSE]
  
  # 6. z-score per gene
  lcpm_z <- t(scale(t(lcpm_sub)))
  lcpm_z[is.na(lcpm_z)] <- 0
  
  # 7. melt
  df <- melt(lcpm_z)
  colnames(df) <- c("Row.names", "Sample", "Zscore")
  
  # 8. add pretty gene labels from merged_df (SYMBOL)
  #    de_df now has same order as common_ids
  id2sym <- setNames(de_df$SYMBOL, de_df$Row.names)
  df$Gene <- id2sym[df$Row.names]
  
  # if SYMBOL is missing for some, fall back to Row.names
  df$Gene[is.na(df$Gene) | df$Gene == ""] <- df$Row.names[is.na(df$Gene) | df$Gene == ""]
  
  # 9. add sample/group info
  if (!is.null(design.tab) &&
      all(c("SampleID", "SampleGroup") %in% colnames(design.tab))) {
    df <- merge(df,
                design.tab[, c("SampleID", "SampleGroup")],
                by.x = "Sample",
                by.y = "SampleID",
                all.x = TRUE)
  } else {
    df$SampleGroup <- "All"
  }
  
  # 10. clean sample labels
  df$Sample_short <- gsub("^SAMN", "", df$Sample)
  
  # order samples by group
  df <- df[order(df$SampleGroup, df$Sample_short), ]
  df$Sample_short <- factor(df$Sample_short,
                            levels = unique(df$Sample_short))
  
  # order genes (top at top)
  df$Gene <- factor(df$Gene, levels = rev(unique(df$Gene)))
  
  # 11. plot
  p <- ggplot(df, aes(x = Sample_short, y = Gene, fill = Zscore)) +
    geom_tile() +
    facet_grid(~ SampleGroup, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "navy", mid = "white", high = "firebrick3", midpoint = 0) +
    labs(
      title = sprintf("DE genes (|logFC| ≥ %g, FDR ≤ %g)", logFC_cutoff, fdr_cutoff),
      x = "Sample",
      y = "Gene",
      fill = "Z-score"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
      axis.text.y = element_text(size = 7),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text = element_text(face = "bold")
    )
  
  pdf(outfile,
      width = 6,
      height = max(4, min(10, nrow(de_df) * 0.25)))
  print(p)
  dev.off()
  
  invisible(p)
}
