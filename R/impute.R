library(imputeLCMD)
library(impute)

#' Flag proteins missing from an entire group
#'
#' TRUE for proteins that are entirely missing in at least one whole
#' condition group (structural/MNAR, likely below the limit of detection),
#' as opposed to scattered/random missingness (MAR).
#'
#' @param mat Log2 intensity matrix (genes x samples) with missing values.
#' @param cond Group label of each column of `mat`.
#' @return A logical vector, one element per row of `mat`.
classify_mnar <- function(mat, cond) {
  apply(mat, 1, function(x) any(tapply(x, cond, function(y) all(is.na(y)))))
}

#' Impute missing intensities
#'
#' Detection-limit-aware imputation. Gaps that most likely reflect a protein
#' below the detection limit are filled with low values drawn by MinProb
#' (imputeLCMD); the remaining gaps are treated as missing at random and filled
#' by k-nearest neighbours (impute).
#'
#' @details
#' Rules (`rule`):
#' * `"partial_mnar"` (default): MinProb for a protein absent from every run of
#'   a group, and also for a group's gaps when the protein is detected in every
#'   run of the other group but missing from at least half (not all) of this
#'   group's runs. A protein present with the bait in every run but only
#'   sporadically in the controls is then not pulled towards the control
#'   intensities of similar proteins, which would shrink its fold change. All
#'   other gaps by k-nearest neighbours.
#' * `"mixed"`: MinProb only for proteins absent from every run of a group; all
#'   other gaps by k-nearest neighbours. Reproduces results from before the
#'   default changed.
#' * `"knn"`: every gap by k-nearest neighbours (for benchmarking).
#' * `"minprob"`: every gap by MinProb (for benchmarking).
#'
#' MinProb is applied to the full matrix in its native orientation (runs as
#' columns), so its reference distribution is each run's intensity
#' distribution. `DEP::impute(fun = "mixed")` is not used because it transposes
#' the matrix before calling MinProb on the missing-not-at-random subset, which
#' computes the reference across proteins instead and gave unstable,
#' sometimes implausibly high, draws.
#'
#' @param mat Normalised log2 intensity matrix (genes x samples) with missing values.
#' @param cond Group label of each column of `mat`.
#' @param q Quantile of each run's intensity distribution used by MinProb.
#' @param tune_sigma Scaling of MinProb's standard deviation.
#' @param seed Random seed for MinProb.
#' @param rule Missing-value rule: `"partial_mnar"` (default), `"mixed"`, `"knn"` or `"minprob"`; see Details. `"knn"` and `"minprob"` are provided for benchmarking.
#' @return The matrix with every missing value imputed.
impute_mixed <- function(mat, cond, q = 0.01, tune_sigma = 1, seed = 1000000,
                         rule = c("partial_mnar", "mixed", "knn", "minprob")) {
  rule <- match.arg(rule)
  mnar <- classify_mnar(mat, cond)

  # colmax = 1: impute.knn() otherwise stops when any sample is > 80 % missing,
  # which happens for sparse controls after filtering on the bait (values for
  # samples under the limit are unchanged)
  mar_knn <- impute::impute.knn(mat, colmax = 1)$data

  set.seed(seed)
  mnar_minprob <- imputeLCMD::impute.MinProb(mat, q = q, tune.sigma = tune_sigma)
  if (rule == "knn") return(mar_knn)
  if (rule == "minprob") return(mnar_minprob)

  out <- mat
  na_idx <- is.na(out)
  out[na_idx & !mnar] <- mar_knn[na_idx & !mnar]
  out[na_idx & mnar] <- mnar_minprob[na_idx & mnar]

  if (rule == "partial_mnar") {
    grp <- unique(cond)
    nmiss <- sapply(grp, function(g) rowSums(na_idx[, cond == g, drop = FALSE]))
    if (is.null(dim(nmiss))) nmiss <- matrix(nmiss, nrow = 1)
    for (j in seq_along(grp)) {
      cols <- which(cond == grp[j])
      other_complete <- rowSums(nmiss[, -j, drop = FALSE]) == 0
      flag <- !mnar & other_complete & nmiss[, j] > 0 & nmiss[, j] >= length(cols) / 2
      sub <- na_idx
      sub[!flag, ] <- FALSE
      sub[, -cols] <- FALSE
      out[sub] <- mnar_minprob[sub]
    }
  }
  out
}
