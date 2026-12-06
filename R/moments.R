# Elliptical moment estimates used by QUADRO.

# Catoni's robust coordinate-wise location estimator.
#
# Solves the M-estimating equation for the influence function
#   psi(t) = sign(t) log(1 + |t| + t^2 / 2)
# by bisection on each coordinate.  The variance bound and confidence level
# follow the Python implementation and the paper's Section 4.1.
catoni_mean <- function(X) {
  X <- as.matrix(X)
  n <- nrow(X)
  d <- ncol(X)
  variance_bound <- 3 * max(apply(X, 2, stats::var))
  if (!is.finite(variance_bound) || variance_bound <= .Machine$double.eps) {
    return(colMeans(X))
  }
  log_inverse_confidence <- min(2 * log(max(n, d)), n / 4)
  alpha <- sqrt(
    2 * log_inverse_confidence * (n - 2 * log_inverse_confidence) /
      (n * n * variance_bound)
  )
  if (!is.finite(alpha) || alpha <= 0) {
    return(colMeans(X))
  }
  lower <- apply(X, 2, min)
  upper <- apply(X, 2, max)
  for (iter in seq_len(70)) {
    midpoint <- (lower + upper) / 2
    residual <- alpha * (X - rep(midpoint, each = n))
    influence <- sign(residual) * log1p(abs(residual) + residual^2 / 2)
    positive <- colSums(influence) > 0
    lower <- ifelse(positive, midpoint, lower)
    upper <- ifelse(positive, upper, midpoint)
  }
  (lower + upper) / 2
}

# Kendall tau-a correlation matrix converted to the sin(pi * tau / 2) scale.
#
# stats::cor(method = "kendall") returns tau-b, which corrects for ties.
# Multiply by sqrt(untied_i * untied_j) / choose(n, 2) to recover tau-a,
# mirroring the Python reference implementation.
kendall_correlation <- function(X) {
  X <- as.matrix(X)
  n <- nrow(X)
  d <- ncol(X)
  pairs <- n * (n - 1) / 2
  if (d == 1) {
    return(matrix(1, 1, 1))
  }
  untied <- numeric(d)
  for (j in seq_len(d)) {
    counts <- table(X[, j])
    untied[j] <- pairs - sum(counts * (counts - 1) / 2)
  }
  tau_b <- suppressWarnings(stats::cor(X, method = "kendall"))
  tau_b[!is.finite(tau_b)] <- 0
  diag(tau_b) <- 0
  tau_a <- tau_b * outer(sqrt(untied), sqrt(untied)) / pairs
  correlation <- sin(pi * tau_a / 2)
  diag(correlation) <- 1
  correlation
}

# Nearest positive-semidefinite matrix in the max norm (paper equation 11).
#
# ADMM with the Moreau identity for the max-norm proximal map.  Only run when
# the robust covariance has a negative eigenvalue.
nearest_psd_max_norm <- function(matrix, tol = 1e-7, max_iter = 2000) {
  matrix <- symmetrize(matrix)
  eigenvalues <- eigen(matrix, symmetric = TRUE, only.values = TRUE)$values
  if (min(eigenvalues) >= 0) {
    return(matrix)
  }
  primal <- matrix
  dual <- matrix(0, nrow(matrix), ncol(matrix))
  rho <- 1
  scale <- max(1, sqrt(sum(matrix^2)))
  psd <- matrix
  for (iter in seq_len(max_iter)) {
    decomposition <- eigen(symmetrize(primal - dual), symmetric = TRUE)
    psd <- decomposition$vectors %*%
      (pmax(decomposition$values, 0) * t(decomposition$vectors))
    psd <- symmetrize(psd)
    offset <- psd + dual - matrix
    radius <- 1 / rho
    absolute <- abs(offset)
    if (sum(absolute) <= radius) {
      projection <- offset
    } else {
      ordered <- sort(as.vector(absolute), decreasing = TRUE)
      cumulative <- cumsum(ordered)
      indices <- seq_along(ordered)
      active <- max(which(ordered > (cumulative - radius) / indices))
      level <- (cumulative[active] - radius) / (active + 1)
      projection <- sign(offset) * pmax(abs(offset) - level, 0)
    }
    updated <- matrix + offset - projection
    dual <- dual + psd - updated
    primal_residual <- sqrt(sum((psd - updated)^2))
    dual_residual <- rho * sqrt(sum((updated - primal)^2))
    residual <- max(primal_residual, dual_residual)
    primal <- updated
    if (primal_residual > 10 * dual_residual) {
      rho <- 2 * rho
      dual <- dual / 2
    } else if (dual_residual > 10 * primal_residual) {
      rho <- rho / 2
      dual <- 2 * dual
    }
    if (residual <= tol * scale) {
      return(symmetrize(psd))
    }
  }
  warning("QUADRO covariance PSD projection did not converge")
  symmetrize(psd)
}

#' Estimate class moments for QUADRO
#'
#' Estimate one class's mean vector and covariance matrix.  With
#' \code{robust = TRUE} the function uses Catoni location/scale estimates and a
#' Kendall-tau-a correlation matrix, then projects the result onto the positive
#' semidefinite cone; otherwise it uses the ordinary sample moments.
#'
#' @param X Numeric matrix with observations in rows.
#' @param robust Logical; use the robust elliptical estimates (default
#'   \code{TRUE}).
#' @param ridge Non-negative ridge added to the covariance diagonal.
#' @return A list with components \code{mean} and \code{covariance}.
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(100), ncol = 5)
#' quadro_moments(X)
quadro_moments <- function(X, robust = TRUE, ridge = 1e-4) {
  X <- as.matrix(X)
  n <- nrow(X)
  d <- ncol(X)
  if (n < 2) {
    stop("at least two observations are required to estimate moments")
  }
  if (!is.numeric(ridge) || length(ridge) != 1 || ridge < 0) {
    stop("ridge must be a non-negative scalar")
  }
  if (!robust) {
    mean <- colMeans(X)
    centered <- sweep(X, 2, mean, "-")
    covariance <- crossprod(centered) / (n - 1)
  } else {
    mean <- catoni_mean(X)
    variance <- pmax(catoni_mean(X^2) - mean^2, ridge)
    correlation <- kendall_correlation(X)
    covariance <- correlation * sqrt(outer(variance, variance))
    covariance <- nearest_psd_max_norm(symmetrize(covariance))
  }
  covariance <- symmetrize(covariance) + ridge * diag(d)
  list(mean = as.numeric(mean), covariance = covariance)
}

# Sparse inverse covariance by CLIME.
#
# Solves, for every column j,
#   min ||w||_1  subject to  ||S w - e_j||_inf <= regularization,
# with a small ADMM.  The result is symmetrised by taking the entry with the
# smaller absolute value, as in the Python implementation.
clime_precision <- function(covariance, regularization = 0.1,
                            rho = 1, max_iter = 1000, tol = 1e-7) {
  S <- symmetrize(as.matrix(covariance))
  d <- ncol(S)
  if (regularization < 0) {
    stop("regularization must be non-negative")
  }
  largest <- max(abs(eigen(S, symmetric = TRUE, only.values = TRUE)$values))
  lipschitz <- rho * max(largest^2, .Machine$double.eps)
  precision <- matrix(0, d, d)
  for (column in seq_len(d)) {
    target <- numeric(d)
    target[column] <- 1
    w <- numeric(d)
    z <- target
    u <- numeric(d)
    for (iter in seq_len(max_iter)) {
      Sw <- as.vector(S %*% w)
      gradient <- rho * as.vector(crossprod(S, Sw - z + u))
      w_new <- soft_threshold(w - gradient / lipschitz, 1 / lipschitz)
      z_old <- z
      Sw <- as.vector(S %*% w_new)
      z <- pmin(pmax(Sw + u, target - regularization),
                target + regularization)
      u <- u + Sw - z
      primal <- sqrt(sum((Sw - z)^2))
      dual <- rho * sqrt(sum(as.vector(crossprod(S, z - z_old))^2))
      w <- w_new
      if (max(primal, dual) <= tol * sqrt(d)) {
        break
      }
    }
    precision[, column] <- w
  }
  transposed <- t(precision)
  ifelse(abs(precision) <= abs(transposed), precision, transposed)
}

# Estimate the elliptical tail parameter gamma from squared Mahalanobis radii.
estimate_kurtosis <- function(X, mean, covariance,
                              precision = c("clime", "inverse"),
                              clime_lambda = 0.1) {
  precision <- match.arg(precision)
  X <- as.matrix(X)
  centered <- sweep(X, 2, mean, "-")
  inverse <- if (precision == "clime") {
    clime_precision(covariance, clime_lambda)
  } else {
    tryCatch(solve(covariance), error = function(e) {
      stop("covariance is singular; use precision = 'clime'")
    })
  }
  radius_squared <- rowSums((centered %*% inverse) * centered)
  d <- ncol(X)
  max(mean(radius_squared^2) / (d * (d + 2)) - 1, 0)
}

# Mean and variance of Q(X) = X' omega X - 2 delta'X in one class.
projected_moments <- function(omega, delta, mean, covariance, gamma) {
  product <- omega %*% covariance
  trace <- sum(diag(product))
  shifted <- as.vector(omega %*% mean) - delta
  location <- trace + as.numeric(crossprod(mean, omega %*% mean)) -
    2 * sum(delta * mean)
  variance <- 2 * (1 + gamma) * sum(product * t(product)) +
    gamma * trace^2 +
    4 * sum(shifted * as.vector(covariance %*% shifted))
  list(
    mean = as.numeric(location),
    variance = max(as.numeric(variance), .Machine$double.eps)
  )
}
