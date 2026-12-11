# Proximity-Labeling DEP Toolkit

## Introduction

Proximity-labeling (PL) proteomics is a technique for mapping a protein's
local interaction neighborhood in living cells. A promiscuous labeling
enzyme — a biotin ligase (BioID, TurboID) or engineered peroxidase (APEX) —
is fused to a bait protein of interest and expressed in cells. Upon
activation, the enzyme covalently tags proteins within a short radius with
biotin. Biotinylated proteins are then enriched with streptavidin beads,
digested, and identified/quantified by mass spectrometry, yielding a
snapshot of the bait's proximal interactome — including transient and
weak interactions that co-IP/AP-MS approaches often miss — rather than a
strict binary interaction list. Because labeling is spatial and
activity-driven rather than affinity-driven, the resulting quantitative
data has analytical characteristics (background labeling, bait/enzyme
activity variability, non-random missingness) that differ from standard
AP-MS data and shape most of this toolkit's design choices, described next.

### Bioinformatic limitations of proximity-labeling (BioID/TurboID/APEX) data

PL data poses several analytical challenges beyond standard AP-MS/expression
proteomics, which shape this toolkit's design:

- **Non-specific, stochastic biotinylation** blurs true interactors with
  background — needs stringent thresholds and control comparisons.
- **Streptavidin pulldown contaminants** (carboxylases, keratins) appear in
  every sample regardless of bait — needs CRAPome-style filtering.
- **MNAR-dominated missingness** — low-abundance proteins go missing
  non-randomly, requiring MNAR-aware imputation rather than plain kNN/mean.
- **Variable bait expression/enzyme activity across replicates** adds
  intensity shifts independent of true biology — requires normalization.
- **No single DEA method is robust alone** — different methods' assumptions
  make them differently sensitive to the noise above, motivating a
  multi-method consensus rather than one test.
- **Small replicate numbers**, typical of these experiments, further favor
  consensus scoring over strict single-test correction.

## Project Description

Variants in the transcription factor WT1 (Wilms tumor 1) cause severe,
progressive glomerulopathy marked by heavy proteinuria and progression to
end-stage kidney disease (ESKD). WT1 is expressed as two major isoforms,
WT1(+)KTS and WT1(-)KTS, distinguished by the inclusion or exclusion of
three amino acids (KTS) between the third and fourth zinc fingers; the two
isoforms have both overlapping and distinct functions. WT1 is known to
regulate the expression of many essential podocyte proteins, but its
transcriptional co-activators and co-repressors remain unidentified.

This project uses proximity-dependent labeling to define the WT1
interactome and to resolve the distinct and overlapping roles of the
WT1(+)KTS and WT1(-)KTS isoforms — the toolkit in this repository
implements the downstream differential-enrichment analysis (DEA) pipeline
for that data.

<img src="Figs/ProximalLabling.png" width="1500"/>


## Installation

The toolkit installs as an R package (R >= 4.3, Bioconductor >= 3.20), or can still be used as plain
sourced `.R` files (see Usage). Either way it depends on several CRAN and Bioconductor packages:

```r
install.packages(c(
  "dplyr", "tidyr", "purrr", "tibble", "data.table", "readr",
  "imputeLCMD", "metap"
))
# if you have not install BioManager, please install it.

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "limma", "impute", "DEP", "DEqMS", "MSstats", "proDA",
  "ROTS", "qvalue", "MsCoreUtils"
))
```

Then install the package from a clone of this repository and run the unit tests:

```bash
R CMD INSTALL ProxLabToolkit          # or: remotes::install_github("gucascau/ProxLabToolkit")
Rscript ProxLabToolkit/tests/test_core.R
```

A container with every dependency pinned to Bioconductor 3.20 is described in `docker/Dockerfile`:

```bash
docker build -f docker/Dockerfile -t proxlabtoolkit:1.0.0 .
docker run --rm -v "$PWD":/work -w /work proxlabtoolkit:1.0.0 Rscript Examples/example_NegKTSwt_vs_Mock.R
```

Runtime: one comparison (3 vs 3 replicates, 2,261 proteins, all six methods + count branch) took
29 minutes on 4 cores (peak memory 3.5 GB); MSstats is the slowest step.

## Usage

```r
# 1. Load the toolkit: library(ProxLabToolkit) if installed, or source the files
library(ProxLabToolkit)
# for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

# 2. Define the comparison (which sample columns make up each group)
spec <- comparison_spec(
  name        = "negtKTSwt_R467W_vs_Mock",
  group1_name = "negtKTSwt_R467W_Ind", group1_cols = paste0("negtKTSwt_R467W_Ind_", 1:3),
  group2_name = "Mock_Ind",            group2_cols = paste0("Mock_Ind_", 1:3),
  max_na      = 3
)

# 3. Point at the input files (psm_dir/msstats_path/contaminant_list_path are optional)
#   please note our combined_protein.csv, psm_dir, msstats are results from Fragepipe
paths <- list(
  combined_protein_path = "path/to/combined_protein.csv",
  psm_dir                = "path/to/psm_dir/",
  msstats_path           = "path/to/MSstats.csv",
  contaminant_list_path  = NULL,
  crapome_path           = "Datasets/crapome_reprint-apms.org.csv",  # optional
  out_dir                = "path/to/output/"
)

# 4. Run the full pipeline - consensus DEPs are called automatically
out  <- run_pl_dea(spec, paths)
out$deps   # same as out$combined filtered by call_deps() with the opts$dep_* cutoffs

# Or re-call with different cutoffs on the already-computed consensus table:
deps <- call_deps(out$combined, p_col = "FinaladjP_FisherCorrected",
                   logfc_cutoff = 0.25, min_methods = 3)
```


See [Examples/example_R467W_vs_Mock.R](Examples/example_R467W_vs_Mock.R) for a
complete, already-validated run. 
You can edit each section in the example code and run the example directly
The detailed tutorial is also available [Examples/Tutorials.Rmd]

``` r
Rscript Examples/example_R467W_vs_Mock.R

```

## Outputs
- Per-method results are written to `out_dir/<Method>/` with the logFC, Pvalue and P adjusted values 
- Normalized + imputed expression matrix to `out_dir/<name>__normalized_imputed_matrix.csv`. 
- Consensus table to `out_dir/<name>__FinalCombinedPvalue_IntegratedMethods.csv`. 
- Final called DEPs to `out_dir/<name>__DEPs.csv` (using `opts$dep_p_col`/ `dep_p_cutoff`/`dep_logfc_cutoff`/`dep_min_methods`, defaulting to correlation-corrected Fisher + logFC + ≥3-method consensus). 
- If `paths$crapome_path` is supplied, the consensus, fused and DEPs tables gain CRAPome background columns: `CRAPome_n_found`, `CRAPome_Freq` (fraction of the 343 reprint-apms.org control runs the gene was detected in), `CRAPome_AvgSC`, `CRAPome_MaxSC`, and `CRAPome_Flag` (`CRAPome_Freq >= options$crapome_freq_cutoff`, default 0.2). Flagging is annotation only - flagged proteins stay in every table.

## Key function contracts

| Function | Purpose |
| --- | --- |
| `load_fragpipe_protein(path, organism)` | Load FragPipe `combined_protein.csv`, dedupe by `Gene`, strip `_HUMAN`. |
| `load_contaminant_list()` / `filter_contaminants()` | CRAPome-style contaminant filtering; ships a small placeholder list (keratins, trypsin, albumin) — supply your own CRAPome export for real use. |
| `load_crapome(path)` / `annotate_crapome(df, crapome, gene_col, freq_cutoff = 0.2)` | Summarise a full CRAPome matrix export (e.g. `Datasets/crapome_reprint-apms.org.csv`) into per-gene detection frequency / spectral counts across control runs, join those onto a result table with a `CRAPome_Flag` (annotation only, nothing is removed). Used automatically by `run_pl_dea()`/`run_pl_interactome()` when `paths$crapome_path` is set. |
| `extract_intensity_matrix(df, spec)` | Build the intensity matrix for a comparison, filtering by max NA per row. |
| `log2_quantile_normalize(mat)` | log2 + `limma::normalizeBetweenArrays`. |
| `classify_mnar()` / `impute_mixed()` | Classify MNAR vs MAR per protein; kNN for MAR, `imputeLCMD::impute.MinProb()` for MNAR (DEP's own `fun="mixed"` is broken for small MNAR subsets — don't use it). Default `rule = "partial_mnar"` also treats a group's gaps as below the detection limit when the protein is complete in the other group and missing in at least half of this group's runs (typical of true proximal proteins with sparse controls); `rule = "mixed"` (set via `run_pl_dea(options = list(impute_rule = "mixed"))`) reproduces the earlier behaviour. |
| `run_limma`, `run_deqms`, `run_rots` | Three DEA methods sharing one imputed matrix + condition vector; each returns a standardized, Gene-keyed table. `run_deqms` needs `load_psm_counts()` and reports DEqMS's PSM-count-moderated statistics (limma's are kept as `limma_*` columns). A Wilcoxon rank-sum test is deliberately not included: with 3 vs 3 replicates its smallest attainable p-value is 0.1. |
| `run_dep_package(intens_raw, spec)` | DEP-package-native pipeline (`make_se` → `filter_missval` → `normalize_vsn` → impute → `test_diff` → `get_results`). |
| `run_proda(intens_tran, spec)` | proDA-based DEA on the log2-only (not quantile-normalized) matrix. |
| `run_msstats(msstats_csv_path, spec)` | MSstats-based DEA, reading directly from the raw MSstats CSV rather than `combined_protein.csv`. |
| `combine_pvalues(results_list, methods, id_col)` | Consensus scoring across methods: Fisher/Tippett/Stouffer/empirical-permutation p-value combination (BH-adjusted) plus a correlation-corrected Fisher (Kost & McDermott) and per-protein vote counts (`n_methods_tested`/`n_methods_hit`), plus `max_logFC`. Plain Fisher/Tippett/Stouffer assume independent methods, which isn't true here (most share the same intensity matrix) — prefer `FinaladjP_FisherCorrected` or vote counting for calling. |
| `call_deps(combined, p_col, logfc_col, p_cutoff = 0.05, logfc_cutoff = 0.25, min_methods = NULL)` | Adjusted-P and logFC cutoffs for calling consensus DEPs: `p<=p_cutoff & abs(logFC)>logfc_cutoff`. Defaults to plain Fisher for continuity; pass `p_col = "FinaladjP_FisherCorrected"` for the correlation-adjusted version. Optionally pass `min_methods` to also require ≥N individual methods to hit their own thresholds (`n_methods_hit`), combining the p-value and vote-counting approaches. |
| `call_deps_vote(combined, min_methods = 3)` | Vote-counting-only alternative to `call_deps()`: calls a protein a DEP purely on ≥`min_methods` methods hitting their own thresholds, with no combined p-value/logFC requirement. |
| `run_pl_dea(spec, paths, options)` | Orchestrates the full pipeline: writes the normalized+imputed matrix, per-method CSVs, the consensus table, and the called DEPs list (`__DEPs.csv`); returns all of them (`$dat_log_exp`, `$results`, `$combined`, `$deps`). |
| `run_count_branch(pro_file_update, spec)` | SAINT-*inspired* (not the published SAINTexpress tool - a from-scratch reimplementation of the same idea) two-component negative-binomial mixture on spectral counts, EM-fit jointly across all proteins. Returns `P_count` (posterior probability of being a true interactor) and `count_logFC` per protein. |
| `fuse_branches(count_results, intensity_combined)` | Fuses the count branch and intensity branch into one `Fused_Score` (naive-Bayes combination of both branches' posterior probabilities) plus a categorical `Evidence` tag (`Both`/`Count_only`/`Intensity_only`/`Neither`), each branch's positive call using its own threshold (`count_posterior >= count_cutoff` (0.75); `FinaladjP_FisherCorrected <= intensity_p_cutoff` (0.05) `& abs(max_logFC) > intensity_logfc_cutoff` (0.25)). |
| `run_pl_interactome(spec, paths, options)` | Runs `run_pl_dea()` + `run_count_branch()` and fuses them (`fuse_branches()`) into `__FusedInteractomeScore.csv`. Re-writes `__DEPs.csv` as the *union* of the intensity-consensus DEPs and any `Evidence == "Count_only"` proteins (spectral-count-confirmed but not intensity-consensus-called - e.g. because MaxLFQ quantification is unreliable for proteins identified from only shared/non-unique peptides), each row tagged `Confidence`: `"High"` (`Both`), `"Count_only"`, or `"Standard"` (intensity-consensus DEP without count corroboration). |

## Directory layout

```
WT1/scripts/ProxLabToolkit/
  R/
    load_data.R          # FragPipe protein loader + gene dedup, PSM-count loader, MSstats raw loader
    contaminants.R        # contaminant list loader + filter step, CRAPome frequency annotation
    preprocess.R           # intensity matrix extraction (0->NA, column select/reorder, NA-count filter), log2 + quantile normalize
    impute.R                # MNAR classification + validated mixed KNN/MinProb imputation
    dea_matrix_methods.R    # run_limma, run_deqms, run_rots (share the same imputed matrix + cond vector)
    dea_dep_package.R       # run_dep_package (wraps DEP's own make_se -> filter_missval -> normalize_vsn -> impute -> test_diff pipeline)
    dea_proda.R             # run_proda
    dea_msstats.R           # run_msstats
    consensus.R              # combine_pvalues (Fisher/Tippett/Stouffer/empirical-permutation, ported from PvalueIntegration.Rmd) + call_deps threshold helper
    run_pipeline.R            # run_pl_dea(spec, paths, options) orchestrator; sources all files above
  example_R467W_vs_Mock.R     # demo: runs the full toolkit for the one comparison we already validated, for side-by-side comparison against the existing Rmd's output
  PLAN.md                     # this file
```

## License

ProxLabToolkit is released under the MIT License; see [LICENSE.md](LICENSE.md).
