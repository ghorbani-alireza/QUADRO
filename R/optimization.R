# Sparse Rayleigh-quotient optimisation for QUADRO.
#
# The objective is
#   (1/2) * [ L0 + kappa * L1 + lambda_Q * ||omega||_1
#             + lambda_L * ||delta||_1 ]
# subject to E[Q | class 1] - E[Q | class 2] = 1 and omega = omega',
# where L_c is the projected second moment of Q in class c.

# Gradient of the smooth part of the objective with respect to (omega, delta).
smooth_gradient <- function(means, covariances, gamma, kappa, omega, delta) {
  d <- length(delta)
  quadratic <- matrix(0, d, d)
  linear <- numeric(d)
  weights <- c(1, kappa)
  for (k in seq_len(2)) {
    mu <- means[[k]]
    Sigma <- covariances[[k]]
    weight <- weights[k]
    shifted <- as.vector(omega %*% mu) - delta
    sigma_shifted <- as.vector(Sigma %*% shifted)
    cross <- tcrossprod(sigma_shifted, mu)
    trace <- sum(omega * t(Sigma))
    quadratic <- quadratic + weight * (
      4 * (1 + gamma) * (Sigma %*% omega %*% Sigma) +
        2 * gamma * trace * Sigma +
        4 * (cross + t(cross))
    )
    linear <- linear - weight * 8 * sigma_shifted
  }
  list(quadratic = symmetrize(quadratic), linear = linear)
}

#' Fit the QUADRO core optimisation
#'
#' Solve the constrained sparse quadratic Rayleigh problem for the quadratic
#' weight matrix \code{omega} and linear weight vector \code{delta}.
#'
#' @param mu1,mu2 Numeric class mean vectors.
#' @param Sigma1,Sigma2 Numeric class covariance matrices.
#' @param gamma Elliptical tail parameter.
#' @param kappa Weight of the second class relative to the first.
#' @param lambda_quadratic Non-negative L1 penalty on \code{omega}.
#' @param lambda_linear Non-negative L1 penalty on \code{delta}.
#' @param rho ADMM penalty parameter.
#' @param max_iter Maximum number of outer iterations.
#' @param tol Convergence tolerance.
#' @param solver Either \code{"admm"} (default) or \code{"linearized_alm"}.
#' @return A list with \code{omega}, \code{delta}, \code{iterations},
#'   \code{residual}, and \code{converged}.
#' @export
#' @examples
#' set.seed(1)
#' X <- rbind(matrix(rnorm(50), 10, 5), matrix(rnorm(50, 0.5), 10, 5))
#' y <- rep(0:1, each = 10)
#' m1 <- quadro_moments(X[y == 0, ])
#' m2 <- quadro_moments(X[y == 1, ])
#' fit <- quadro_core(m1$mean, m2$mean, m1$covariance, m2$covariance,
#'                    gamma = 0, kappa = 1, max_iter = 50)
#' dim(fit$omega)
quadro_core <- function(mu1, mu2, Sigma1, Sigma2, gamma = 0, kappa = 1,
                        lambda_quadratic = 0.01, lambda_linear = 0.01,
                        rho = 1, max_iter = 2000, tol = 1e-5,
                        solver = c("admm", "linearized_alm")) {
  solver <- match.arg(solver)
  if (lambda_quadratic < 0 || lambda_linear < 0) {
    stop("QUADRO penalties must be non-negative")
  }
  if (rho <= 0 || tol <= 0 || max_iter < 1) {
    stop("rho, tol, and max_iter must be positive")
  }
  means <- list(as.numeric(mu1), as.numeric(mu2))
  covariances <- list(symmetrize(as.matrix(Sigma1)), symmetrize(as.matrix(Sigma2)))
  if (length(means[[1]]) != length(means[[2]]) ||
      nrow(covariances[[1]]) != length(means[[1]]) ||
      nrow(covariances[[2]]) != length(means[[2]])) {
    stop("means and covariance matrices have inconsistent dimensions")
  }
  if (solver == "admm") {
    solve_quadro_admm(
      means, covariances, gamma, kappa,
      lambda_quadratic, lambda_linear,
      rho = rho, max_iter = max_iter, tol = tol
    )
  } else {
    solve_quadro_alm(
      means, covariances, gamma, kappa,
      lambda_quadratic, lambda_linear,
      rho = rho, max_iter = max_iter, tol = tol
    )
  }
}

# Matrix-free ADMM for the paper's constrained L1 problem (equation 8).
solve_quadro_admm <- function(means, covariances, gamma, kappa,
                              lambda_quadratic, lambda_linear,
                              rho = 1, max_iter = 2000, tol = 1e-5) {
  d <- length(means[[1]])
  size <- d * d + d

  unpack <- function(vector) {
    omega <- matrix(vector[seq_len(d * d)], d, d)
    list(
      omega = symmetrize(omega),
      delta = as.numeric(vector[d * d + seq_len(d)])
    )
  }
  pack <- function(omega, delta) c(as.vector(omega), as.numeric(delta))

  contrast_matrix <- covariances[[1]] + tcrossprod(means[[1]]) -
    covariances[[2]] - tcrossprod(means[[2]])
  contrast <- pack(contrast_matrix, -2 * (means[[1]] - means[[2]]))
  if (sqrt(sum(contrast^2)) < 1e-12) {
    stop("QUADRO cannot separate identical estimated class moments")
  }

  gradient <- function(vector) {
    current <- unpack(vector)
    value <- smooth_gradient(
      means, covariances, gamma, kappa, current$omega, current$delta
    )
    pack(value$quadratic, value$linear)
  }
  operator <- function(vector) gradient(vector) + rho * vector

  # Jacobi preconditioner: diagonal of the smooth Hessian plus rho.
  weights <- c(1, kappa)
  diagonal_quadratic <- matrix(0, d, d)
  diagonal_linear <- numeric(d)
  for (k in seq_len(2)) {
    mu <- means[[k]]
    Sigma <- covariances[[k]]
    weight <- weights[k]
    diagonal <- diag(Sigma)
    diagonal_quadratic <- diagonal_quadratic + weight * (
      2 * (1 + gamma) * (tcrossprod(diagonal) + Sigma^2) +
        2 * gamma * Sigma^2 +
        2 * (tcrossprod(diagonal, mu^2) + tcrossprod(mu^2, diagonal)) +
        4 * Sigma * tcrossprod(mu)
    )
    diagonal_linear <- diagonal_linear + weight * 8 * diagonal
  }
  diagonal <- pack(diagonal_quadratic, diagonal_linear) + rho
  preconditioner <- function(vector) vector / diagonal

  inner_tol <- min(1e-7, tol / 10)
  inner_max <- max(1000, 10 * size)
  constraint_direction <- cg_solve(
    operator, contrast,
    precond = preconditioner, tol = inner_tol, max_iter = inner_max
  )
  denominator <- sum(contrast * constraint_direction)
  if (!is.finite(denominator) || abs(denominator) < 1e-14) {
    stop("QUADRO constraint system is singular")
  }

  penalties <- pack(
    matrix(lambda_quadratic, d, d),
    rep(lambda_linear, d)
  )
  sparse <- numeric(size)
  dual <- numeric(size)
  primal <- numeric(size)
  converged <- FALSE
  primal_residual <- Inf
  dual_residual <- Inf
  iteration <- 0L
  for (iteration in seq_len(max_iter)) {
    previous <- sparse
    unconstrained <- cg_solve(
      operator, rho * (sparse - dual), x0 = primal,
      precond = preconditioner, tol = inner_tol, max_iter = inner_max
    )
    primal <- unconstrained + constraint_direction *
      ((1 - sum(contrast * unconstrained)) / denominator)
    shifted <- primal + dual
    sparse <- soft_threshold(shifted, penalties / rho)
    dual <- dual + primal - sparse
    primal_residual <- sqrt(sum((primal - sparse)^2))
    dual_residual <- rho * sqrt(sum((sparse - previous)^2))
    limit <- tol * max(1, sqrt(sum(primal^2)), sqrt(sum(sparse^2)))
    if (max(primal_residual, dual_residual) <= limit) {
      converged <- TRUE
      break
    }
  }
  if (!converged) {
    warning("QUADRO optimizer did not converge; increase max_iter or adjust rho")
  }

  normalization <- sum(contrast * sparse)
  if (abs(normalization) < 1e-12) {
    stop("QUADRO optimizer produced an infeasible zero direction")
  }
  solution <- unpack(sparse / normalization)
  list(
    omega = solution$omega,
    delta = solution$delta,
    iterations = iteration,
    residual = max(primal_residual, dual_residual),
    converged = converged
  )
}

# Author-style alternating linearised augmented Lagrangian.
solve_quadro_alm <- function(means, covariances, gamma, kappa,
                             lambda_quadratic, lambda_linear,
                             rho = 1, max_iter = 2000, tol = 1e-5,
                             max_inner_iter = 2000) {
  d <- length(means[[1]])
  contrast_q <- covariances[[1]] + tcrossprod(means[[1]]) -
    covariances[[2]] - tcrossprod(means[[2]])
  contrast_l <- -2 * (means[[1]] - means[[2]])
  if (sqrt(sum(contrast_q^2)) + sqrt(sum(contrast_l^2)) < 1e-12) {
    stop("QUADRO cannot separate identical estimated class moments")
  }

  contrast <- function(omega, delta) {
    sum(contrast_q * omega) + sum(contrast_l * delta)
  }

  hessian_q <- function(vector) {
    matrix <- symmetrize(matrix(vector, d, d))
    gradient <- smooth_gradient(
      means, covariances, gamma, kappa, matrix, numeric(d)
    )$quadratic
    as.vector(gradient + rho * sum(contrast_q * matrix) * contrast_q)
  }

  tau_q <- if (d == 1) {
    as.numeric(hessian_q(1))
  } else {
    power_iteration(hessian_q, d * d)
  }
  hessian_l <- 8 * (covariances[[1]] + kappa * covariances[[2]]) +
    rho * tcrossprod(contrast_l)
  tau_l <- max(
    eigen(symmetrize(hessian_l), symmetric = TRUE, only.values = TRUE)$values
  )
  tau_q <- max(as.numeric(tau_q) * 1.01, .Machine$double.eps)
  tau_l <- max(as.numeric(tau_l) * 1.01, .Machine$double.eps)

  omega <- matrix(0, d, d)
  delta <- numeric(d)
  multiplier <- 0
  converged <- FALSE
  residual <- Inf
  inner_residual <- Inf
  iteration <- 0L

  for (iteration in seq_len(max_iter)) {
    previous_q <- omega
    previous_l <- delta
    inner_residual <- Inf
    for (inner in seq_len(max_inner_iter)) {
      value <- smooth_gradient(means, covariances, gamma, kappa, omega, delta)
      gradient_q <- value$quadratic +
        (multiplier + rho * (contrast(omega, delta) - 1)) * contrast_q
      updated_q <- symmetrize(
        soft_threshold(omega - gradient_q / tau_q, lambda_quadratic / tau_q)
      )
      value <- smooth_gradient(
        means, covariances, gamma, kappa, updated_q, delta
      )
      gradient_l <- value$linear +
        (multiplier + rho * (contrast(updated_q, delta) - 1)) * contrast_l
      updated_l <- soft_threshold(
        delta - gradient_l / tau_l, lambda_linear / tau_l
      )
      inner_residual <- max(
        tau_q * sqrt(sum((updated_q - omega)^2)),
        tau_l * sqrt(sum((updated_l - delta)^2))
      )
      omega <- updated_q
      delta <- updated_l
      if (inner_residual <= tol / 4) {
        break
      }
    }
    feasibility <- contrast(omega, delta) - 1
    multiplier <- multiplier + rho * feasibility
    residual <- max(
      abs(feasibility),
      sqrt(sum((omega - previous_q)^2)),
      sqrt(sum((delta - previous_l)^2)),
      inner_residual
    )
    if (residual <= tol) {
      converged <- TRUE
      break
    }
  }
  if (!converged) {
    warning(
      "QUADRO ALM optimizer did not converge; increase iteration limits or adjust rho"
    )
  }
  normalization <- contrast(omega, delta)
  if (abs(normalization) < 1e-12) {
    stop("QUADRO ALM optimizer produced an infeasible zero direction")
  }
  list(
    omega = omega / normalization,
    delta = delta / normalization,
    iterations = iteration,
    residual = residual,
    converged = converged
  )
}
