#' Obtain Scaling or Whitening Matrix
#'
#' Returns a scaling or whitening matrix derived from a pooled
#' estimate of the covariance matrix of the distributions.
#'
#' @noRd
#'
#' @param distributions List of matrices representing empirical probability
#'    distributions.
#' @param type `"scale"` for scaling matrix or any of the whitening
#'    methods implemented in the `whitening` package
#'    (`"ZCA"`, `"ZCA-cor"`, `"PCA"`, `"PCA-cor"`, `"Cholesky"`).
#'  @param equal_weighting If `TRUE` (default), the pooled
#'    covariance matrix is the mean of covariance matrices
#'    of the individual distributions. If `FALSE`, the
#'    matrices representing the distributions are concatenated
#'    and the covariance matrix of this combined matrix is used.
#'
#' @return A scaling or whitening matrix.
get_trafo <- function(distributions, type, equal_weighting = TRUE) {

  if (equal_weighting) {
    sigmas <- lapply(distributions, stats::cov)
    joint_sigma <- Reduce(`+`, sigmas) / length(sigmas)
  } else {
    combined_distribution <- Reduce(rbind, distributions)
    joint_sigma <- stats::cov(combined_distribution)
  }

  if (type == "scale") return(diag(sqrt(1/diag(joint_sigma))))
  whitening::whiteningMatrix(joint_sigma, method = type)
}
