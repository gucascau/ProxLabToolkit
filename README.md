# ProxLabToolkit

Calibrated differential-enrichment analysis for proximity-labeling proteomics (BioID, TurboID, miniTurbo, APEX).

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

ProxLabToolkit calls proteins enriched over matched controls in proximity-labeling experiments (BioID, TurboID,
miniTurbo, APEX) quantified with FragPipe. It runs six intensity-based tests (limma, DEqMS, ROTS, proDA, DEP and
MSstats) on one normalized matrix with detection-limit-aware imputation, combines their P values with a correction for
their dependence so that error rates stay calibrated, and adds an independent spectral-count model whose evidence is
fused with the intensity consensus into one score per protein.

The toolkit was developed and benchmarked on published proximity-labeling data: public ProteomeXchange projects
reprocessed with one FragPipe workflow and scored comparison by comparison. Calibration was tested on
control-versus-control comparisons, sensitivity on semi-synthetic spike-ins, and accuracy on real comparisons against
protein localization and known interactions. The QC-passing comparisons were integrated into the Human Proximity Atlas,
a protein-proximity map built from these studies, and new experiments can be placed onto it. As one application, the
toolkit was used to define the proximity interactome of the transcription factor WT1, whose isoforms and disease
variants regulate podocyte gene expression.

The analysis code of the study, including the benchmarks and the atlas, is at
[gucascau/HumanProximityAtlas-analysis](https://github.com/gucascau/HumanProximityAtlas-analysis).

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
#   combined_protein.csv, the per-sample psm.tsv files and MSstats.csv are FragPipe outputs
paths <- list(
  combined_protein_path = "path/to/combined_protein.csv",
  psm_dir                = "path/to/psm_dir/",
  msstats_path           = "path/to/MSstats.csv",
  contaminant_list_path  = NULL,
  crapome_path           = "Datasets/crapome_reprint-apms.org.csv",  # optional
  out_dir                = "path/to/output/"
)

# 4. Run the full pipeline (intensity consensus + spectral-count branch + fusion);
#    enriched proteins are called automatically
out  <- run_pl_interactome(spec, paths)
out$deps    # called proteins, with Fused_Score, Evidence and Confidence
out$fused   # every protein scored by both branches
# run_pl_dea(spec, paths) runs the intensity branch only

# Or re-call with different cutoffs on the already-computed consensus table:
deps <- call_deps(out$combined, p_col = "FinaladjP_FisherCorrected",
                   logfc_cutoff = 0.25, min_methods = 3)
```


See [Examples/example_NegKTSwt_vs_Mock.R](Examples/example_NegKTSwt_vs_Mock.R) for a complete run on one
comparison, and [Examples/Tutorials.Rmd](Examples/Tutorials.Rmd) for a step-by-step tutorial:

```bash
Rscript Examples/example_NegKTSwt_vs_Mock.R
```

Every exported function has a help page (`?run_pl_interactome`, `?impute_mixed`, ...). The vignettes describe the
statistics (`vignette("statistical_methods", package = "ProxLabToolkit")`) and every output column
(`vignette("output_columns", package = "ProxLabToolkit")`).

## Outputs

`run_pl_interactome()` writes to `paths$out_dir` (`<name>` is the comparison name); every column is described in
`vignette("output_columns")`:

- `<name>__DEPs.csv`: the called proteins. Default call: dependence-corrected, BH-adjusted consensus P ≤ 0.05
  (`FinaladjP_FisherCorrected`), `max_logFC` > 0.25 and at least three methods agreeing (`n_methods_hit` ≥ 3), plus
  proteins supported by spectral counts only (`Confidence == "Count_only"`).
- `<name>__FusedInteractomeScore.csv`: every protein scored by both branches, with all per-method, consensus,
  count-branch and fused columns (`Fused_Score`, `Evidence`).
- `<name>__FinalCombinedPvalue_IntegratedMethods.csv`: the intensity-branch consensus table.
- `<name>__normalized_imputed_matrix.csv`: the normalized, imputed log2 intensity matrix.
- `<Method>/<name>__<Method>_results.csv`: each method's own results.
- If `paths$crapome_path` is supplied, the consensus, fused and DEPs tables gain CRAPome background columns: `CRAPome_n_found`, `CRAPome_Freq` (fraction of the 343 reprint-apms.org control runs the gene was detected in), `CRAPome_AvgSC`, `CRAPome_MaxSC`, and `CRAPome_Flag` (`CRAPome_Freq >= options$crapome_freq_cutoff`, default 0.2). Flagging is annotation only - flagged proteins stay in every table.

## Main functions

Each function has a help page with its arguments and return value.

| Step | Functions |
| --- | --- |
| Define a comparison | `comparison_spec()` |
| Read FragPipe outputs | `load_fragpipe_protein()`, `load_psm_counts()`, `load_peptide_support()`, `load_msstats_raw()` |
| Contaminants and CRAPome | `load_contaminant_list()`, `filter_contaminants()`, `load_crapome()`, `annotate_crapome()` (annotation only; nothing is removed) |
| Normalize and impute | `extract_intensity_matrix()`, `log2_quantile_normalize()`, `impute_mixed()` (detection-limit-aware; `rule = "partial_mnar"` by default) |
| Intensity-based tests | `run_limma()`, `run_rots()`, `run_deqms()`, `run_proda()`, `run_dep_package()`, `run_msstats()` |
| Consensus | `combine_pvalues()` (dependence-corrected Fisher combination, `max_logFC`, method votes), `add_corrected_fisher()` |
| Calls | `call_deps()` (adjusted P, enrichment and method-vote cut-offs), `call_deps_vote()` |
| Spectral-count branch | `run_count_branch()`, `fit_saint_style_mixture()` (a two-component negative-binomial mixture inspired by SAINT; not the SAINTexpress software) |
| Fusion | `to_posterior()`, `fuse_branches()` |
| Whole pipeline | `run_pl_interactome()` (both branches and fusion), `run_pl_dea()` (intensity branch only) |

## Directory layout

```
ProxLabToolkit/
  R/
    load_data.R            # comparison spec; FragPipe protein, PSM, peptide and MSstats readers
    contaminants.R         # contaminant list and CRAPome annotation
    preprocess.R           # intensity matrix extraction, log2 + quantile normalization
    impute.R               # detection-limit-aware imputation
    dea_matrix_methods.R   # limma, DEqMS, ROTS
    dea_proda.R            # proDA
    dea_dep_package.R      # DEP
    dea_msstats.R          # MSstats
    consensus.R            # consensus P values, method votes, calls
    count_model.R          # spectral-count branch
    fusion.R               # fusion of the two branches
    run_pipeline.R         # run_pl_dea(), run_pl_interactome()
  man/                     # help pages (generated from the R/ comments with roxygen2)
  vignettes/               # statistical methods; output files and columns
  tests/test_core.R        # unit tests
  Examples/                # example run and tutorial
  Datasets/                # CRAPome export used for annotation
  docker/Dockerfile        # container with pinned dependencies
```

## License

ProxLabToolkit is released under the MIT License; see [LICENSE.md](LICENSE.md).
