#' Sliced Wasserstein Distance
#'
#' @description
#' Estimates the pairwise sliced Wasserstein distances between empirical distributions
#' represented as matrices using Monte Carlo simulation. This is a wrapper
#' around `compute_all_distances()`.
#'
#' Optionally, a matrix `thetas` can be supplied. Each row of `thetas` will
#' be interpreted as a projection direction. These rows do not have to be
#' unit vectors, allowing users to transform the projection directions
#' rather than the matrices.
#'
#'
#' @param distributions List of matrices representing empirical distributions.
#' @param p Order of sliced Wasserstein distance. Defaults to 2.
#' @param thetas Optionally, a matrix, each row of which represents
#'    a projection direction.
#' @param L If no `thetas` are provided, `L` random projection directions are
#'    generated. Defaults to 50.
#' @param seed Optional random seed.
#' @param verbose If `TRUE`, show progress.
#'
#' @return Matrix with estimated sliced Wasserstein distances of order `p` the distributions.
#' @export
#'
#' @examples
#' M1 <- matrix(rnorm(50), ncol = 5)
#' M2 <- matrix(rnorm(250), ncol = 5)
#' M3 <- matrix(rcauchy(75), ncol = 5)
#' sliced_wasserstein(list(M1, M2, M3), L = 20, verbose = FALSE)
sliced_wasserstein <- function(distributions, p = 2, thetas = NULL, L = 50, seed = NULL,
                               verbose = TRUE) {
  if (length(distributions) < 2) stop("At least two input distributions are required.")

  d <- ncol(distributions[[1]])
  for (distr in distributions) {
    if (ncol(distr) != d) stop("All matrices should have the same number of columns.")
  }

  if (!is.null(thetas)) {
    if (ncol(thetas) != d) {
      stop("thetas should be a matrix with the same number of columns as the distributions.")
    }
    L <- nrow(thetas)
  } else {
    if (!is.null(seed)) {
      set.seed(seed)
    }
    thetas <- generate_directions(L, d)
  }

  all_dist <- compute_all_distances(distributions, p = p, thetas = thetas,
                                    verbose = verbose, average = TRUE)
  if (ncol(all_dist) == 2) {
    all_dist <- all_dist[1, 2]
  }

  all_dist
}
#' Pairwise Wasserstein Distances Along Projection Directions Between Several Empirical Distributions
#'
#' This function computes Wasserstein distances between the projections
#' of several empirical directions along specified projection directions.
#' The projection directions can optionally be transformed by means of a linear map.
#' The functions can output the distances along each projection direction,
#' or the distances averaged over projection directions.
#' If the projection directions are uniformly sampled from the unit sphere
#' (using `generate_directions()`), the averaged version estimates the
#' sliced Wasserstein distances.
#'
#' @section Averaging:
#'
#' When using `average = TRUE`, the distances are raised to the p-th power,
#' averaged for each distribution pair, and then the p-th root is computed.
#'
#' @param distributions A list of matrices representing empirical distributions.
#' @param thetas A matrix, each row of which represents a projection direction.
#' @param A Optionally, a matrix used to transform each projection direction.
#' @param p Order of the Wasserstein distances. Defaults to 2.
#' @param verbose If `TRUE`, show progress.
#' @param average If `FALSE`, the distance matrix for each projection direction is output.
#'    If `TRUE`, the distance matrices for the different projection directions are averaged.
#'    See details below.
#' @param test_idx Optionally, a vector of indices. If supplied, skip the
#'    distance computations between distribution pairs whose indices both occur
#'    in this vector.
#'
#' @return If `keep_projections = TRUE`, a list of matrices containing
#'  p-Wasserstein distances raised to the p-th power,
#'  one for each projection direction;
#'  otherwise, a matrix with the averages of the p-Wasserstein distances
#'  raised to the p-th power.
#' @export
#'
#' @examples
#' M1 <- matrix(rnorm(50), ncol = 5)
#' M2 <- matrix(rnorm(50), ncol = 5)
#' M3 <- matrix(rnorm(250), ncol = 5)
#'
#' # Sliced Wasserstein of order 2
#' my_directions <- generate_directions(20, 5)
#' compute_all_distances(list(M1, M2, M3), my_directions,
#'   average = TRUE, verbose = FALSE)
#'
#' # Sliced Wasserstein of order 1
#' compute_all_distances(list(M1, M2, M3), my_directions, p = 1,
#'   average = TRUE, verbose = FALSE)
#'
#' # Marginal squared 2-Wasserstein distances:
#' marginal_wass <- compute_all_distances(list(M1, M2, M3), diag(1, 5),
#'   average = FALSE, verbose = FALSE)
#' marginal_wass[[3]] # along third dimension
#'
#' # Reweight projection directions (shear transformation)
#' A <- diag(c(4, 0.5, 3, 2, 1))
#' shear_wass <- compute_all_distances(list(M1, M2, M3), diag(1, 5), A = A,
#'   average = FALSE, verbose = FALSE)
#' shear_wass[[3]]
compute_all_distances <- function(
    distributions, thetas = NULL, A = NULL, p = 2, verbose = TRUE,
    average = FALSE, test_idx = NULL
) {
  if (is.null(thetas)) {
    if (verbose) message("No projection directions (thetas) supplied. Assuming univariate distributions.")
    thetas <- matrix(1, 1, 1)
    average <- TRUE
  }

  d <- ncol(thetas)
  L <- nrow(thetas)
  N <- length(distributions)

  if (!is.null(A)) {
    if (verbose) message("Transforming...")
    thetas <- thetas %*% A
  }

  if (verbose && d*L > 1) message("Projecting...")
  projections <- lapply(distributions, project_and_sort, thetas)

  if (verbose && d*L > 1) {
    message("Computing distances...")
    pb <- utils::txtProgressBar(min = 0, max = L, style = 3)
  }

  distance_list <- vector("list", L)
  for (ell in 1:L) {

    distance_matrix <- matrix(0, nrow = N, ncol = N)
    for (i in 1:(N-1)) {
      for (j in (i+1):N) {
        if (i %in% test_idx && j %in% test_idx) {
          distance_matrix[i, j] <- NA
          distance_matrix[j, i] <- NA
          next
        }
        current_distance <- nw_corner_distance(projections[[i]][, ell],
          projections[[j]][, ell], p = p, presorted = TRUE)
        if (average) current_distance <- current_distance^p
        distance_matrix[i, j] <- current_distance
        distance_matrix[j, i] <- current_distance
      }
    }
    distance_list[[ell]] <- distance_matrix
    if (verbose && d*L > 1) utils::setTxtProgressBar(pb, ell)
  }
  if (verbose) cat("\n")

  if (!average) return(distance_list)

  M <- matrix(0, nrow = N, ncol = N)
  for (ell in seq_len(L)) {
    M <- M + distance_list[[ell]]
  }
  (M / L)^(1/p)
}
