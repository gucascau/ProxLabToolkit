library(dplyr)

#' Intensity branch of the pipeline for one comparison
#'
#' Run the full proximity-labeling DEP pipeline for one comparison spec:
#' load FragPipe protein table -> (optional) contaminant filter -> extract
#' intensity matrix -> log2/quantile normalize -> mixed MAR/MNAR impute ->
#' Limma/DEqMS/ROTS/DEP/proDA/(optional MSstats) -> consensus.
#'
#' `paths`: combined_protein_path (required), psm_dir (optional - skips DEqMS
#' if omitted), msstats_path (optional - skips MSstats if omitted),
#' contaminant_list_path (optional), combined_peptide_path (optional - adds a
#' min_peptides_per_sample QC column to the consensus/DEPs tables, flagging
#' proteins whose MaxLFQ intensity rests on very few peptides in some sample;
#' purely informational, doesn't filter anything), crapome_path (optional - a
#' full CRAPome matrix export such as Datasets/crapome_reprint-apms.org.csv;
#' adds CRAPome_* background-frequency columns to the consensus/DEPs tables,
#' see load_crapome()/annotate_crapome()), out_dir (required).
#' `options`: organism, rots_B/rots_K/rots_seed, impute_seed, impute_rule
#' ("partial_mnar" (default), "mixed", "knn" or "minprob"; see impute_mixed()), contaminants
#' (a pre-loaded character vector, takes precedence over contaminant_list_path),
#' dep_p_col/dep_p_cutoff/dep_logfc_cutoff/dep_min_methods (passed straight to
#' call_deps() for the final DEPs list - see its docs in consensus.R),
#' crapome (a pre-loaded load_crapome() table, takes precedence over
#' crapome_path), crapome_freq_cutoff (CRAPome_Flag = TRUE when found in at
#' least this fraction of CRAPome controls). Flagging is annotation only -
#' no protein is ever removed on CRAPome evidence. reuse_methods (character
#' vector, e.g. c("DEP", "proDA", "MSstats")): reload these methods'
#' <out_dir>/<method>/<name>__<method>_results.csv from an earlier run instead
#' of running them; the other methods are run as usual. Listing all of them
#' redoes only the consensus, count branch and fusion.
#'
#' @param spec A comparison spec from [comparison_spec()].
#' @param paths Named list of input and output paths; see Details.
#' @param options Named list of settings overriding the defaults; see Details.
#' @return A list with `results` (per-method tables), `combined` (consensus table), `deps` (called proteins), `dat_log_exp` (imputed matrix), `intens_raw` and `protein_table`. Tables are also written to `paths$out_dir`.
run_pl_dea <- function(spec, paths, options = list()) {
  opts <- modifyList(list(
    organism = "Homo sapiens",
    rots_B = 10000, rots_K = 500, rots_seed = 1234,
    impute_seed = 1000000, impute_rule = "partial_mnar",
    dep_p_col = "FinaladjP_FisherCorrected", dep_p_cutoff = 0.05,
    dep_logfc_cutoff = 0.25, dep_min_methods = 3,
    direction = "up", fisher_correction = "robust",
    crapome_freq_cutoff = 0.2
  ), options)

  dir.create(paths$out_dir, showWarnings = FALSE, recursive = TRUE)

  pro <- load_fragpipe_protein(paths$combined_protein_path, organism = opts$organism)

  contaminants <- opts$contaminants
  if (is.null(contaminants) && !is.null(paths$contaminant_list_path)) {
    contaminants <- load_contaminant_list(paths$contaminant_list_path)
  }
  if (!is.null(contaminants)) {
    pro <- filter_contaminants(pro, contaminants)
  }

  intens_raw <- extract_intensity_matrix(pro, spec)
  norm <- log2_quantile_normalize(intens_raw)
  cond <- c(rep(spec$group1_label, length(spec$group1_cols)),
            rep(spec$group2_label, length(spec$group2_cols)))
  dat_log_exp <- impute_mixed(norm$intens_tran_normalized, cond, seed = opts$impute_seed,
                              rule = opts$impute_rule)

  write.csv(data.frame(Gene = rownames(dat_log_exp), dat_log_exp, check.names = FALSE),
            file.path(paths$out_dir, paste0(spec$name, "__normalized_imputed_matrix.csv")),
            row.names = FALSE)

  gene_map <- pro[, c("Protein", "Gene")]

  results <- list()
  reuse <- opts$reuse_methods
  for (method in reuse) {
    # reload each listed method's table saved by an earlier run
    results[[method]] <- read.csv(file.path(paths$out_dir, method,
                                            paste0(spec$name, "__", method, "_results.csv")),
                                  check.names = FALSE)
  }
  todo <- function(method) !(method %in% reuse)
  if (todo("Limma")) results$Limma <- run_limma(dat_log_exp, spec)
  if (todo("ROTS")) results$ROTS <- run_rots(dat_log_exp, spec, B = opts$rots_B, K = opts$rots_K, seed = opts$rots_seed)
  if (todo("DEP")) results$DEP <- run_dep_package(intens_raw, spec)
  if (todo("proDA")) results$proDA <- run_proda(norm$intens_tran, spec)

  if (todo("DEqMS")) {
    if (!is.null(paths$psm_dir)) {
      sample_labels <- c(spec$group1_cols, spec$group2_cols)
      psm <- load_psm_counts(paths$psm_dir, sample_labels)
      psm <- min_psm_for_comparison(psm, sample_labels)
      psm <- psm %>% left_join(gene_map, by = "Protein")
      min_psm_by_gene <- setNames(psm$min_psm, psm$Gene)
      psm_cols <- paste0(sample_labels, "_psm")
      median_psm_by_gene <- setNames(apply(as.data.frame(psm)[, psm_cols, drop = FALSE], 1,
                                           function(x) median(as.numeric(x))), psm$Gene)
      # NULL (DEqMS failed even with the median-count fallback) leaves DEqMS out of the consensus
      results$DEqMS <- run_deqms(dat_log_exp, spec, min_psm_by_gene, median_psm_by_gene)
    } else {
      message("paths$psm_dir not supplied - skipping DEqMS (needs per-sample psm.tsv PSM counts).")
    }
  }

  if (todo("MSstats")) {
    if (!is.null(paths$msstats_path)) {
      msstats_raw <- load_msstats_raw(paths$msstats_path)
      results$MSstats <- run_msstats(msstats_raw, spec, gene_map)
    } else {
      message("paths$msstats_path not supplied - skipping MSstats.")
    }
  }

  # fixed method order (the consensus does not depend on it, but keeps outputs comparable)
  ord <- c("Limma", "ROTS", "DEP", "proDA", "DEqMS", "MSstats")
  results <- results[c(intersect(ord, names(results)), setdiff(names(results), ord))]
  results <- results[!vapply(results, is.null, logical(1))]

  for (method in setdiff(names(results), reuse)) {
    method_dir <- file.path(paths$out_dir, method)
    dir.create(method_dir, showWarnings = FALSE, recursive = TRUE)
    write.csv(results[[method]],
              file.path(method_dir, paste0(spec$name, "__", method, "_results.csv")),
              row.names = FALSE)
  }

  combined <- combine_pvalues(results, direction = opts$direction, correction = opts$fisher_correction)

  if (!is.null(paths$combined_peptide_path)) {
    sample_labels <- c(spec$group1_cols, spec$group2_cols)
    pep_support <- load_peptide_support(paths$combined_peptide_path, sample_labels)
    pep_support <- min_peptide_support_for_comparison(pep_support, sample_labels)
    combined <- combined %>%
      left_join(pep_support[, c("Gene", "min_peptides_per_sample")], by = c("ID" = "Gene"))
  } else {
    message("paths$combined_peptide_path not supplied - skipping peptide-support QC column.")
  }

  crapome <- opts[["crapome"]]
  if (is.null(crapome) && !is.null(paths$crapome_path)) {
    crapome <- load_crapome(paths$crapome_path)
  }
  if (!is.null(crapome)) {
    combined <- annotate_crapome(combined, crapome, gene_col = "ID",
                                  freq_cutoff = opts$crapome_freq_cutoff)
  } else {
    message("paths$crapome_path not supplied - skipping CRAPome annotation.")
  }

  write.csv(combined,
            file.path(paths$out_dir, paste0(spec$name, "__FinalCombinedPvalue_IntegratedMethods.csv")),
            row.names = FALSE)

  deps <- call_deps(combined, p_col = opts$dep_p_col, p_cutoff = opts$dep_p_cutoff,
                     logfc_cutoff = opts$dep_logfc_cutoff, min_methods = opts$dep_min_methods,
                     direction = opts$direction)
  write.csv(deps, file.path(paths$out_dir, paste0(spec$name, "__DEPs.csv")),
            row.names = FALSE)

  list(results = results, combined = combined, deps = deps, dat_log_exp = dat_log_exp,
       intens_raw = intens_raw, protein_table = pro)
}

#' Run the full ProxLabToolkit pipeline for one comparison
#'
#' Full dual-branch interactome pipeline: runs the intensity branch
#' (run_pl_dea()) and the count branch (run_count_branch(), SAINT-style EM
#' mixture on spectral counts vs the same matched control) and fuses them
#' (fuse_branches()) into one bait-vs-control confidence score plus an
#' interpretable Count/Intensity/Both/Neither evidence tag. Also re-writes
#' run_pl_dea()'s DEPs.csv: starts from the intensity-consensus DEPs
#' (call_deps() on the intensity branch alone), then unions in any
#' Evidence == "Count_only" proteins from the fused table - genes the
#' spectral-count branch confidently calls (count_posterior >= count_cutoff)
#' but that never cleared the intensity-consensus threshold (e.g. because
#' MaxLFQ quantification is unreliable for them - see fuse_branches() docs
#' and the KMT2C example). Joins the count/intensity posteriors, Fused_Score,
#' and Evidence columns onto every row, plus a `Confidence` column: "High"
#' (Evidence == "Both"), "Count_only" (added purely on count-branch
#' evidence), "Standard" (intensity-consensus DEP without count
#' corroboration - typically Evidence == "Intensity_only", since with the
#' default aligned cutoffs an intensity-consensus DEP will always also pass
#' fuse_branches()'s own, looser intensity_positive check).
#' If a CRAPome is supplied (paths$crapome_path or options$crapome), the
#' CRAPome_* columns carry through to the fused table and the final DEPs
#' (flag only - nothing is removed).
#'
#' @param spec A comparison spec from [comparison_spec()].
#' @param paths Named list of input and output paths, as for [run_pl_dea()].
#' @param options Named list of settings, as for [run_pl_dea()], plus `count_model` (list of arguments for [fit_saint_style_mixture()]), `count_cutoff`, `intensity_p_cutoff` and `intensity_logfc_cutoff` (passed to [fuse_branches()]).
#' @return The list returned by [run_pl_dea()] plus `count_results` and `fused`; `deps` is replaced by the final calls with `Fused_Score`, `Evidence` and `Confidence`. Writes `<name>__FusedInteractomeScore.csv`, `<name>__DEPs.csv`, `<name>__FinalCombinedPvalue_IntegratedMethods.csv`, `<name>__normalized_imputed_matrix.csv` and one folder per method to `paths$out_dir`.
#' @examples
#' \dontrun{
#' spec <- comparison_spec(
#'   name = "WT1_vs_Mock",
#'   group1_name = "WT1", group1_cols = c("WT1_1", "WT1_2", "WT1_3"),
#'   group2_name = "Mock", group2_cols = c("Mock_1", "Mock_2", "Mock_3"),
#'   max_na = 3
#' )
#' paths <- list(
#'   combined_protein_path = "fragpipe/combined_protein.csv",
#'   psm_dir = "fragpipe",
#'   out_dir = "results/WT1_vs_Mock"
#' )
#' res <- run_pl_interactome(spec, paths)
#' head(res$deps)
#' }
run_pl_interactome <- function(spec, paths, options = list()) {
  dea <- run_pl_dea(spec, paths, options)

  count_opts <- options$count_model %||% list()
  count_results <- do.call(run_count_branch, c(list(pro_file_update = dea$protein_table, spec = spec), count_opts))

  fused <- fuse_branches(count_results, dea$combined,
                          count_cutoff = options$count_cutoff %||% 0.75,
                          intensity_p_cutoff = options$intensity_p_cutoff %||% 0.05,
                          intensity_logfc_cutoff = options$intensity_logfc_cutoff %||% 0.25,
                          intensity_min_methods = options$dep_min_methods %||% 3,
                          direction = options$direction %||% "up")

  write.csv(fused, file.path(paths$out_dir, paste0(spec$name, "__FusedInteractomeScore.csv")),
            row.names = FALSE)

  count_only_genes <- fused$Gene[fused$Evidence == "Count_only" & !(fused$Gene %in% dea$deps$ID)]
  extra_deps <- dea$combined %>% filter(ID %in% count_only_genes)
  deps_all <- bind_rows(dea$deps, extra_deps)

  fused_cols <- fused[, c("Gene", "count_posterior", "intensity_posterior", "Fused_Score", "Evidence")]
  deps_all <- deps_all %>% left_join(fused_cols, by = c("ID" = "Gene"))
  deps_all$Confidence <- case_when(
    !is.na(deps_all$Evidence) & deps_all$Evidence == "Both" ~ "High",
    !is.na(deps_all$Evidence) & deps_all$Evidence == "Count_only" ~ "Count_only",
    TRUE ~ "Standard"
  )
  dea$deps <- deps_all %>% arrange(desc(Fused_Score))

  write.csv(dea$deps, file.path(paths$out_dir, paste0(spec$name, "__DEPs.csv")),
            row.names = FALSE)

  c(dea, list(count_results = count_results, fused = fused))
}

`%||%` <- function(a, b) if (is.null(a)) b else a
