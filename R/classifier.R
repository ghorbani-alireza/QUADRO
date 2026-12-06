# QUADRO classifier: fit, score, and predict.

# Choose the cutoff that globally minimises the normal-approximation risk.
#
# Stationary points satisfy prior0 * pdf0(c) = prior1 * pdf1(c), which is a
# quadratic equation.  Compare its real roots, the midpoint, and both
# constant-decision limits.
classification_threshold <- function(means, variances, priors) {
  m0 <- means[1]
  m1 <- means[2]
  v0 <- variances[1]
  v1 <- variances[2]
  coefficients <- c(
    0.5 / v1 - 0.5 / v0,
    m0 / v0 - m1 / v1,
    m1^2 / (2 * v1) - m0^2 / (2 * v0) +
      log(priors[1] / priors[2]) + 0.5 * log(v1 / v0)
  )
  roots <- numeric(0)
  if (abs(coefficients[1]) <= 1e-12 * max(1, abs(coefficients[2]))) {
    if (abs(coefficients[2]) >= 1e-12) {
      roots <- -coefficients[3] / coefficients[2]
    }
  } else {
    roots <- polyroot(coefficients)
    roots <- Re(roots[abs(Im(roots)) < 1e-10])
    roots <- roots[is.finite(roots)]
  }
  width <- 12 * sqrt(max(variances))
  candidates <- c(
    roots,
    min(means) - width,
    max(means) + width,
    mean(means)
  )
  risk <- priors[1] * stats::pnorm((candidates - m0) / sqrt(v0)) +
    priors[2] * stats::pnorm((m1 - candidates) / sqrt(v1))
  as.numeric(candidates[which.min(risk)])
}

# Platt-style calibration of the decision values with an unpenalised logistic
# regression on the standardised scores.
calibrate_fit <- function(scores, target) {
  location <- mean(scores)
  spread <- sqrt(mean((scores - location)^2))
  if (!is.finite(spread) || spread <= 0) {
    spread <- 1
  }
  scaled <- (scores - location) / spread
  fit <- suppressWarnings(
    stats::glm(target ~ scaled, family = stats::binomial())
  )
  coefficients <- stats::coef(fit)
  if (any(!is.finite(coefficients))) {
    coefficients <- c(0, 0)
  }
  list(location = location, spread = spread, coefficients = coefficients)
}

calibrate_predict <- function(calibration, scores) {
  scaled <- (scores - calibration$location) / calibration$spread
  eta <- calibration$coefficients[1] + calibration$coefficients[2] * scaled
  1 / (1 + exp(-eta))
}

#' Fit a QUADRO classifier
#'
#' Independent R implementation of the QUADRO method introduced by Fan et al.
#' (2015).  The function estimates robust elliptical moments, solves the sparse
#' quadratic Rayleigh problem, chooses the analytic classification threshold,
#' and calibrates probabilities on the training decision values.
#'
#' @param x Numeric matrix of training predictors (observations in rows).
#' @param y Binary class labels (any two distinct values).
#' @param lambda_quadratic Non-negative L1 penalty on the quadratic weights.
#' @param lambda_linear Non-negative L1 penalty on the linear weights.
#' @param robust Logical; use the robust elliptical moment estimates.
#' @param gamma Elliptical tail parameter, or \code{"auto"} to estimate it from
#'   the data.
#' @param kappa Weight of the second class relative to the first.  If
#'   \code{NULL}, the ratio of the class sizes is used.
#' @param ridge Non-negative ridge added to the covariance diagonal.
#' @param precision Either \code{"clime"} or \code{"inverse"}; method used to
#'   estimate the precision matrix when \code{gamma = "auto"}.
#' @param clime_lambda Regularisation for the CLIME precision estimate, in
#'   \code{[0, 1)}.
#' @param rho ADMM penalty parameter.
#' @param max_iter Maximum number of outer iterations.
#' @param tol Convergence tolerance.
#' @param standardize Logical; standardise the predictors.
#' @param solver Either \code{"admm"} or \code{"linearized_alm"}.
#' @return An object of class \code{"quadro"} with components including
#'   \code{classes}, \code{omega}, \code{delta}, \code{threshold}, and
#'   \code{calibration}.
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_quadro_data(n = 40, p = 5, s0 = 2, seed = 1)
#' fit <- quadro(sim$x, sim$y, max_iter = 100)
#' mean(predict(fit, sim$xtest) != sim$ytest)
quadro <- function(x, y,
                   lambda_quadratic = 0.01,
                   lambda_linear = 0.01,
                   robust = TRUE,
                   gamma = "auto",
                   kappa = NULL,
                   ridge = 1e-4,
                   precision = c("clime", "inverse"),
                   clime_lambda = 0.1,
                   rho = 1,
                   max_iter = 2000,
                   tol = 1e-5,
                   standardize = TRUE,
                   solver = c("admm", "linearized_alm")) {
  solver <- match.arg(solver)
  precision <- match.arg(precision)

  if (!is.numeric(x) && !is.data.frame(x)) {
    stop("x must be a numeric matrix or data frame")
  }
  x <- as.matrix(x)
  if (!is.numeric(x)) {
    stop("x must contain numeric predictors")
  }
  if (nrow(x) != length(y)) {
    stop("x and y have different numbers of observations")
  }
  if (lambda_quadratic < 0 || lambda_linear < 0) {
    stop("QUADRO penalties must be non-negative")
  }
  if (ridge <= 0 || rho <= 0 || tol <= 0 || max_iter < 1) {
    stop("ridge, rho, tol, and max_iter must be positive")
  }
  if (is.character(gamma)) {
    if (length(gamma) != 1 || gamma != "auto") {
      stop("gamma must be 'auto' or a finite non-negative number")
    }
  } else if (!is.numeric(gamma) || length(gamma) != 1 ||
             !is.finite(gamma) || gamma < 0) {
    stop("gamma must be 'auto' or a finite non-negative number")
  }
  if (!is.null(kappa) &&
      (!is.numeric(kappa) || length(kappa) != 1 ||
       !is.finite(kappa) || kappa <= 0)) {
    stop("kappa must be a positive number or NULL")
  }
  if (!is.finite(clime_lambda) || clime_lambda < 0 || clime_lambda >= 1) {
    stop("clime_lambda must be in [0, 1)")
  }

  y <- as.vector(y)
  classes <- sort(unique(y))
  if (length(classes) != 2) {
    stop("QUADRO requires exactly two classes")
  }
  counts <- as.integer(vapply(classes, function(label) sum(y == label), 1L))
  if (any(counts < 2)) {
    stop("QUADRO requires at least two observations in each class")
  }

  transformer <- standardize_fit(x, standardize, standardize)
  transformed <- standardize_apply(x, transformer)
  groups <- lapply(classes, function(label) {
    transformed[y == label, , drop = FALSE]
  })
  moments <- lapply(groups, quadro_moments, robust = robust, ridge = ridge)
  means <- lapply(moments, `[[`, "mean")
  covariances <- lapply(moments, `[[`, "covariance")
  priors <- counts / sum(counts)
  effective_kappa <- if (is.null(kappa)) counts[2] / counts[1] else kappa

  if (identical(gamma, "auto")) {
    kurtosis <- vapply(seq_along(groups), function(k) {
      estimate_kurtosis(
        groups[[k]], means[[k]], covariances[[k]],
        precision = precision, clime_lambda = clime_lambda
      )
    }, numeric(1))
    effective_gamma <- sum(kurtosis * counts) / sum(counts)
  } else {
    effective_gamma <- as.numeric(gamma)
  }

  core <- quadro_core(
    means[[1]], means[[2]], covariances[[1]], covariances[[2]],
    gamma = effective_gamma, kappa = effective_kappa,
    lambda_quadratic = lambda_quadratic, lambda_linear = lambda_linear,
    rho = rho, max_iter = max_iter, tol = tol, solver = solver
  )

  projected <- lapply(seq_len(2), function(k) {
    projected_moments(
      core$omega, core$delta, means[[k]], covariances[[k]], effective_gamma
    )
  })
  projected_means <- vapply(projected, `[[`, numeric(1), "mean")
  projected_variances <- vapply(projected, `[[`, numeric(1), "variance")
  threshold <- classification_threshold(
    projected_means, projected_variances, priors
  )

  model <- list(
    classes = classes,
    counts = counts,
    priors = priors,
    scaler = transformer,
    means = means,
    covariances = covariances,
    kappa = effective_kappa,
    gamma = effective_gamma,
    omega = core$omega,
    delta = core$delta,
    projected_means = projected_means,
    projected_variances = projected_variances,
    threshold = threshold,
    lambda_quadratic = lambda_quadratic,
    lambda_linear = lambda_linear,
    robust = robust,
    precision = precision,
    clime_lambda = clime_lambda,
    solver = solver,
    converged = core$converged,
    iterations = core$iterations,
    residual = core$residual
  )
  class(model) <- "quadro"

  training_scores <- quadro_score(model, x)
  model$calibration <- calibrate_fit(
    threshold - training_scores,
    as.integer(y == classes[2])
  )
  model
}

# Quadratic score Q(X) = X' omega X - 2 delta'X on standardised predictors.
quadro_score <- function(object, newdata) {
  transformed <- standardize_apply(newdata, object$scaler)
  as.numeric(
    rowSums((transformed %*% object$omega) * transformed) -
      2 * as.vector(transformed %*% object$delta)
  )
}

#' Predict with a QUADRO classifier
#'
#' @param object A fitted \code{"quadro"} object.
#' @param newdata Numeric matrix of predictors.
#' @param type One of \code{"class"} (default), \code{"prob"}, or
#'   \code{"score"}.  Scores are decision values; positive values indicate the
#'   second class level.
#' @param ... Ignored.
#' @return For \code{type = "class"}, a vector of predicted class labels.  For
#'   \code{type = "prob"}, a two-column matrix of probabilities.  For
#'   \code{type = "score"}, a numeric vector of decision values.
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_quadro_data(n = 40, p = 5, s0 = 2, seed = 1)
#' fit <- quadro(sim$x, sim$y, max_iter = 100)
#' predict(fit, sim$xtest, type = "prob")
predict.quadro <- function(object, newdata,
                           type = c("class", "prob", "score"), ...) {
  type <- match.arg(type)
  newdata <- as.matrix(newdata)
  if (ncol(newdata) != length(object$scaler$center)) {
    stop("newdata has a different number of columns than the training data")
  }
  decision <- object$threshold - quadro_score(object, newdata)
  if (type == "score") {
    return(decision)
  }
  if (type == "prob") {
    probability <- calibrate_predict(object$calibration, decision)
    result <- cbind(1 - probability, probability)
    colnames(result) <- as.character(object$classes)
    return(result)
  }
  ifelse(decision > 0, object$classes[2], object$classes[1])
}

#' Print a QUADRO classifier
#'
#' @param x A fitted \code{"quadro"} object.
#' @param ... Ignored.
#' @return The object, invisibly.
#' @export
print.quadro <- function(x, ...) {
  cat("QUADRO classifier\n")
  cat("  classes:", paste(x$classes, collapse = ", "), "\n")
  cat("  features:", length(x$scaler$center), "\n")
  cat("  robust:", x$robust, " gamma:", signif(x$gamma, 4),
      " solver:", x$solver, "\n")
  cat("  lambda_quadratic:", x$lambda_quadratic,
      " lambda_linear:", x$lambda_linear, "\n")
  cat("  nonzero omega:", sum(x$omega != 0),
      " nonzero delta:", sum(x$delta != 0), "\n")
  cat("  converged:", x$converged, " iterations:", x$iterations, "\n")
  invisible(x)
}
