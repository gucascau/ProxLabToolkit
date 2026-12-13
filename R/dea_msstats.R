library(MSstats)
library(dplyr)

#' Differential enrichment with MSstats
#'
#' MSstats works off FragPipe's separate MSstats.csv (feature-level) export,
#' not combined_protein.csv, and does its own quantification/normalization -
#' so it's given the raw MSstats table plus the comparison spec directly.
#' protein_gene_map should be a 2-column data frame (Protein, Gene) - e.g.
#' `pro_file_update[, c("Protein", "Gene")]` from load_fragpipe_protein() -
#' used to attach gene symbols to MSstats' raw UniProt-style protein IDs.
#'
#' @param msstats_raw Feature-level table from [load_msstats_raw()].
#' @param spec A comparison spec from [comparison_spec()].
#' @param protein_gene_map Data frame with columns `Protein` and `Gene`.
#' @return MSstats' `ComparisonResult` joined to gene symbols, with standardised `logFC`, `P.Value` and `adj.P.Val` columns.
run_msstats <- function(msstats_raw, spec, protein_gene_map) {
  sample_cols <- c(spec$group1_cols, spec$group2_cols)
  raw <- msstats_raw %>%
    mutate(FinalSample = paste0(Condition, "_", BioReplicate)) %>%
    filter(FinalSample %in% sample_cols) %>%
    # Condition -> comparison group (several control conditions can be pooled into one group),
    # BioReplicate -> sample, so replicates of different pooled conditions stay distinct
    mutate(Condition = ifelse(FinalSample %in% spec$group1_cols, spec$group1_name, spec$group2_name),
           BioReplicate = FinalSample)
  if (nrow(raw) == 0) stop("no MSstats rows match the comparison's samples")

  processed <- dataProcess(raw, logTrans = 2)

  contrast_matrix <- matrix(c(-1, 1), nrow = 1)
  colnames(contrast_matrix) <- c(spec$group2_name, spec$group1_name)
  rownames(contrast_matrix) <- paste0(spec$group1_name, "_vs_", spec$group2_name)

  model <- groupComparison(contrast.matrix = contrast_matrix, processed)
  results <- model$ComparisonResult %>% arrange(pvalue)

  results <- results %>% inner_join(protein_gene_map, by = "Protein")
  results$logFC <- results$log2FC
  results$P.Value <- results$pvalue
  results$adj.P.Val <- if ("adj.pvalue" %in% colnames(results)) results$adj.pvalue else NA_real_
  results
}
