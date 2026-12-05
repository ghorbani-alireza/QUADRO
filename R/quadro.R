#' QUADRO: Quadratic Dimension Reduction via Rayleigh Optimization
#'
#' Independent R implementation of the QUADRO method introduced by Fan et al.
#' (2015).  The implementation follows the published algorithm and is not the
#' authors' original MATLAB code.
#'
#' @name QUADRO-package
#' @aliases QUADRO-package
#' @keywords internal
"_PACKAGE"

#' Catoni's robust location estimator
#'
#' Coordinate-wise M-estimator used for the robust moment estimates.
#'
#' @param x Numeric vector.
#' @return A numeric scalar.
#' @keywords internal
Catoni <- function(x) {
  x <- as.numeric(x)
  n <- length(x)
  xm <- mean(x)
  v <- 3 * stats::var(x)
  if (!is.finite(v) || v <= 0 || n < 3) {
    return(xm)
  }
  delta <- 0.05
  alpha <- sqrt(
    2 * log(1 / delta) /
      (n * (v + 2 * v * log(1 / delta) / (n - 2 * log(1 / delta))))
  )
  phi <- function(m) {
    y <- alpha * (x - m)
    sum(ifelse(y >= 0, log1p(y + y^2 / 2), -log1p(-y + y^2 / 2)))
  }
  interval <- range(x)
  root <- tryCatch(
    stats::uniroot(phi, interval, tol = 1e-8)$root,
    error = function(e) xm
  )
  root
}

#' Soft-thresholding
#' @param z Numeric vector.
#' @param lambda Non-negative penalty.
#' @return Numeric vector.
#' @keywords internal
soft_threshold <- function(z, lambda) {
  sign(z) * pmax(abs(z) - lambda, 0)
}

#' Symmetric square root of a positive semi-definite matrix
#' @param A Numeric matrix.
#' @param ridge Small ridge added before decomposition.
#' @return A symmetric matrix.
#' @keywords internal
sqrtm_psd <- function(A, ridge = 1e-8) {
  A <- (A + t(A)) / 2
  eig <- eigen(A + ridge * diag(nrow(A)), symmetric = TRUE)
  values <- pmax(eig$values, 0)
  eig$vectors %*% (sqrt(values) * t(eig$vectors))
}

#' Coordinate-descent lasso
#'
#' Minimize \code{1/(2n) ||X beta - y||^2 + lambda ||beta||_1}.
#'
#' @param X Numeric design matrix.
#' @param y Numeric response.
#' @param lambda Non-negative penalty.
#' @param max_iter Maximum number of sweeps.
#' @param tol Convergence tolerance.
#' @return A numeric coefficient vector.
#' @keywords internal
lasso_cd <- function(X, y, lambda, max_iter = 1000, tol = 1e-7) {
  n <- nrow(X)
  p <- ncol(X)
  XtX <- crossprod(X) / n
  Xty <- crossprod(X, y) / n
  beta <- numeric(p)
  for (iter in seq_len(max_iter)) {
    old <- beta
    for (j in seq_len(p)) {
      partial <- Xty[j] - sum(XtX[j, -j] * beta[-j])
      beta[j] <- soft_threshold(partial, lambda) / XtX[j, j]
    }
    if (max(abs(beta - old)) < tol) {
      break
    }
  }
  beta
}

#' Estimate class moments for QUADRO
#'
#' @param x Numeric matrix of predictors.
#' @param y Class labels (0/1 or 1/2).
#' @param Dist Distribution family: \code{"Normal"}, \code{"t"}, or
#'   \code{"unknown"}.
#' @param quadro0 If non-zero, use Gaussian sample moments.
#' @param para Optional parameter list; may contain \code{df}.
#' @return A list with class means, covariances, sample sizes, and kurtosis.
#' @export
quadro_moments <- function(x, y, Dist = "unknown", quadro0 = 0, para = NULL) {
  x <- as.matrix(x)
  y <- as.numeric(y)
  if (min(y) == 0) {
    y <- y + 1
  }
  if (!all(sort(unique(y)) == c(1, 2))) {
    stop("y must contain exactly two classes coded as 0/1 or 1/2")
  }
  if (is.null(para)) {
    para <- list()
  }
  x1 <- x[y == 1, , drop = FALSE]
  x2 <- x[y == 2, , drop = FALSE]
  n1 <- nrow(x1)
  n2 <- nrow(x2)
  n <- nrow(x)
  d <- ncol(x)
  if (n1 < 2 || n2 < 2) {
    stop("each class needs at least two observations")
  }

  if (Dist == "Normal" || quadro0 != 0) {
    mu1 <- colMeans(x1)
    mu2 <- colMeans(x2)
    Sigma1 <- stats::cov(x1)
    Sigma2 <- stats::cov(x2)
  } else {
    mu1 <- apply(x1, 2, Catoni)
    mu2 <- apply(x2, 2, Catoni)

    robust_covariance <- function(z) {
      mu <- apply(z, 2, Catoni)
      second <- apply(z^2, 2, Catoni)
      variances <- pmax(second - mu^2, 1e-6)
      correlation <- suppressWarnings(stats::cor(z, method = "kendall"))
      correlation[!is.finite(correlation)] <- 0
      correlation <- sin(pi * correlation / 2)
      diag(correlation) <- 1
      sigma <- diag(sqrt(variances)) %*% correlation %*% diag(sqrt(variances))
      sigma <- (sigma + t(sigma)) / 2
      as.matrix(Matrix::nearPD(sigma)$mat)
    }
    Sigma1 <- robust_covariance(x1)
    Sigma2 <- robust_covariance(x2)
  }

  if (Dist == "Normal") {
    gamma <- 0
  } else if (Dist == "t") {
    df <- if (!is.null(para$df)) para$df else 6
    gamma <- 2 / (df - 4)
  } else {
    estimate_gamma <- function(z, mu, sigma) {
      precision <- tryCatch(
        solve(sigma),
        error = function(e) MASS::ginv(sigma)
      )
      centered <- sweep(z, 2, mu)
      radius <- rowSums((centered %*% precision) * centered)
      max(mean(radius^2) / (ncol(z) * (ncol(z) + 2)) - 1, 0)
    }
    gamma <- (estimate_gamma(x1, mu1, Sigma1) +
      estimate_gamma(x2, mu2, Sigma2)) / 2
  }

  list(
    d = d, n1 = n1, n2 = n2, n = n, mu1 = mu1, mu2 = mu2,
    Sigma1 = Sigma1, Sigma2 = Sigma2, gamma = gamma
  )
}

#' QUADRO core optimization
#'
#' Solve the constrained sparse Rayleigh-quotient problem for the quadratic
#' weights \code{Omega} and linear weights \code{delta}.
#'
#' @param mu1,mu2 Class mean vectors.
#' @param Sigma1,Sigma2 Class covariance matrices.
#' @param para Parameter list with \code{d}, \code{pi}, \code{kappa},
#'   \code{gamma}, \code{lambda1}, \code{lambda2}, and \code{epsilon}.
#' @return A list with \code{Omega}, \code{delta}, \code{nu}, \code{c},
#'   \code{M}, \code{L1}, and \code{L2}.
#' @export
quadro_core <- function(mu1, mu2, Sigma1, Sigma2, para) {
  d <- para$d
  pi <- para$pi
  kappa <- para$kappa
  gamma <- para$gamma
  lambda1 <- para$lambda1
  lambda2 <- para$lambda2
  epsilon <- if (is.null(para$epsilon)) 1e-5 else para$epsilon
  mu1 <- as.numeric(mu1)
  mu2 <- as.numeric(mu2)
  Sigma1 <- as.matrix(Sigma1)
  Sigma2 <- as.matrix(Sigma2)

  taum <- 4 * (1 + gamma) * (Sigma1 %*% Sigma1 + kappa * (Sigma2 %*% Sigma2)) +
    2 * gamma * (Sigma1 %*% Sigma1 + kappa * (Sigma2 %*% Sigma2)) +
    4 * ((Sigma1 %*% tcrossprod(mu1) +
      kappa * (Sigma2 %*% tcrossprod(mu2)) +
      t(Sigma1 %*% tcrossprod(mu1) +
        kappa * (Sigma2 %*% tcrossprod(mu2))))) / 2
  tau <- sum(taum[upper.tri(taum, diag = TRUE)])
  if (!is.finite(tau) || tau <= 0) {
    tau <- max(1, max(abs(taum)))
  }

  Omega <- matrix(0, d, d)
  delta <- numeric(d)
  nu <- 0
  rho <- 0.5
  error <- 1
  numerator <- 1
  while (error >= epsilon && numerator <= 1000) {
    A <- 4 * (Sigma1 + kappa * Sigma2) +
      2 * rho * tcrossprod(mu1 - mu2)
    b <- 4 * (Sigma1 %*% Omega %*% mu1 +
      kappa * (Sigma2 %*% Omega %*% mu2)) +
      (rho * sum(Omega * t(Sigma1 - Sigma2)) +
        rho * as.numeric(crossprod(mu1, Omega %*% mu1)) -
        rho * as.numeric(crossprod(mu2, Omega %*% mu2)) +
        (rho - nu)) * (mu1 - mu2)
    old_delta <- delta
    root_A <- sqrtm_psd(A)
    response <- tryCatch(
      solve(root_A, b),
      error = function(e) MASS::ginv(root_A) %*% b
    )
    delta <- lasso_cd(root_A, as.numeric(response), lambda2)

    D <- 4 * (1 + gamma) * (Sigma1 %*% Omega %*% Sigma1 +
      kappa * (Sigma2 %*% Omega %*% Sigma2)) +
      2 * gamma * (sum(Omega * t(Sigma1)) * Sigma1 +
        kappa * sum(Omega * t(Sigma2)) * Sigma2) +
      4 * ((Sigma1 %*% tcrossprod(Omega %*% mu1 - delta, mu1) +
        kappa * (Sigma2 %*% tcrossprod(Omega %*% mu2 - delta, mu2)) +
        t(Sigma1 %*% tcrossprod(Omega %*% mu1 - delta, mu1) +
          kappa * (Sigma2 %*% tcrossprod(Omega %*% mu2 - delta, mu2))))) / 2
    old_Omega <- Omega
    Omega <- soft_threshold(Omega - D / tau, lambda1 / tau)
    Omega <- (Omega + t(Omega)) / 2

    M <- -as.numeric(crossprod(mu1, Omega %*% mu1)) +
      as.numeric(crossprod(mu2, Omega %*% mu2)) +
      2 * as.numeric(crossprod(mu1 - mu2, delta)) -
      sum(Omega * t(Sigma1 - Sigma2))
    old_nu <- nu
    nu <- nu + rho * (M - 1)

    error <- max(
      rho * sqrt(sum((delta - old_delta)^2)),
      rho * sqrt(sum((Omega - old_Omega)^2)),
      abs(nu - old_nu) / rho
    )
    numerator <- numerator + 1
  }

  L1 <- 2 * (1 + gamma) * sum((Omega %*% Sigma1) * t(Omega %*% Sigma1)) +
    gamma * sum(Omega * t(Sigma1))^2 +
    4 * as.numeric(crossprod(Omega %*% mu1 - delta,
      Sigma1 %*% (Omega %*% mu1 - delta)))
  L2 <- 2 * (1 + gamma) * sum((Omega %*% Sigma2) * t(Omega %*% Sigma2)) +
    gamma * sum(Omega * t(Sigma2))^2 +
    4 * as.numeric(crossprod(Omega %*% mu2 - delta,
      Sigma2 %*% (Omega %*% mu2 - delta)))

  threshold_risk <- function(t) {
    pi * stats::pnorm((1 - t) * (M / sqrt(max(L1, 1e-12))), lower.tail = FALSE) +
      (1 - pi) * stats::pnorm(t * (M / sqrt(max(L2, 1e-12))), lower.tail = FALSE)
  }
  t_star <- stats::optimize(threshold_risk, c(0, 1))$minimum
  c_value <- (1 - t_star) * (
    sum(Omega * t(Sigma1)) + as.numeric(crossprod(mu1, Omega %*% mu1)) -
      2 * as.numeric(crossprod(mu1, delta))
  ) + t_star * (
    sum(Omega * t(Sigma2)) + as.numeric(crossprod(mu2, Omega %*% mu2)) -
      2 * as.numeric(crossprod(mu2, delta))
  )

  list(
    Omega = Omega, delta = delta, nu = nu, c = c_value,
    M = M, L1 = L1, L2 = L2
  )
}

#' Fit the QUADRO classifier
#'
#' @param x Numeric matrix of training predictors.
#' @param y Training labels (0/1 or 1/2).
#' @param xtest Optional test predictors.
#' @param ytest Optional test labels.
#' @param lambda1 Quadratic penalty.
#' @param lambda2 Linear penalty.
#' @param Dist Distribution family: \code{"Normal"}, \code{"t"}, or
#'   \code{"unknown"}.
#' @param quadro0 If non-zero, use Gaussian sample moments.
#' @param para Optional parameter list.
#' @return An object of class \code{"quadro"}.
#' @export
#' @examples
#' set.seed(1)
#' sim <- simulate_quadro_data(n = 40, p = 5, s0 = 2)
#' fit <- QUADRO(sim$x, sim$y, sim$xtest, sim$ytest)
#' mean(predict(fit, sim$xtest) != sim$ytest)
QUADRO <- function(x, y, xtest = NULL, ytest = NULL, lambda1 = 0,
                   lambda2 = 0, Dist = "unknown", quadro0 = 0, para = NULL) {
  x <- as.matrix(x)
  y_original <- as.numeric(y)
  labels <- sort(unique(y_original))
  if (length(labels) != 2) {
    stop("y must contain exactly two classes")
  }
  if (is.null(para)) {
    para <- list()
  }
  if (is.null(para$epsilon)) {
    para$epsilon <- 1e-5
  }

  moments <- quadro_moments(x, y_original, Dist, quadro0, para)
  pi <- moments$n1 / (moments$n1 + moments$n2)
  kappa <- pi / (1 - pi)
  params <- c(para, list(
    d = moments$d, pi = pi, kappa = kappa, gamma = moments$gamma,
    lambda1 = lambda1, lambda2 = lambda2
  ))
  core <- quadro_core(
    moments$mu1, moments$mu2, moments$Sigma1, moments$Sigma2, params
  )

  fit <- list(
    Omega = core$Omega, delta = core$delta, c = core$c,
    M = core$M, L1 = core$L1, L2 = core$L2, nu = core$nu,
    mu1 = moments$mu1, mu2 = moments$mu2,
    Sigma1 = moments$Sigma1, Sigma2 = moments$Sigma2,
    gamma = moments$gamma, pi = pi, kappa = kappa,
    labels = labels, para = params,
    rayleigh_quotient = core$M^2 / (core$L1 + kappa * core$L2)
  )
  class(fit) <- "quadro"

  if (!is.null(xtest)) {
    fit$train_error <- mean(predict(fit, x) != y_original)
    fit$test_prediction <- predict(fit, xtest)
    if (!is.null(ytest)) {
      fit$test_error <- mean(fit$test_prediction != ytest)
    }
  }
  fit
}

#' Predict with a fitted QUADRO model
#'
#' @param object A fitted \code{"quadro"} object.
#' @param newdata Numeric matrix of new predictors.
#' @param type Return class labels (\code{"class"}) or scores
#'   (\code{"score"}).
#' @param ... Unused.
#' @return Predicted labels or the quadratic score.
#' @export
predict.quadro <- function(object, newdata, type = c("class", "score"), ...) {
  type <- match.arg(type)
  newdata <- as.matrix(newdata)
  if (ncol(newdata) != length(object$delta)) {
    stop("newdata has the wrong number of columns")
  }
  score <- rowSums((newdata %*% object$Omega) * newdata) -
    2 * as.numeric(newdata %*% object$delta) - object$c
  if (type == "score") {
    return(score)
  }
  ifelse(score > 0, object$labels[2], object$labels[1])
}

#' Simulate data for QUADRO examples
#'
#' @param n Number of observations per class.
#' @param p Number of predictors.
#' @param s0 Number of non-zero mean differences.
#' @param rho Pairwise correlation.
#' @param df Degrees of freedom for the t distribution.
#' @param dist Distribution: \code{"normal"} or \code{"t"}.
#' @param seed Random seed.
#' @return A list with \code{x}, \code{y}, \code{xtest}, and \code{ytest}.
#' @export
simulate_quadro_data <- function(n = 100, p = 10, s0 = 3, rho = 0.5,
                                 df = 6, dist = c("normal", "t"), seed = 1) {
  dist <- match.arg(dist)
  set.seed(seed)
  Sigma <- matrix(rho, p, p)
  diag(Sigma) <- 1
  mu1 <- rep(0, p)
  mu2 <- rep(0, p)
  mu2[seq_len(min(s0, p))] <- 1

  draw <- function(mu) {
    z <- MASS::mvrnorm(n, mu, Sigma)
    if (dist == "t") {
      z <- z / sqrt(stats::rchisq(n, df) / df)
    }
    z
  }
  x <- rbind(draw(mu1), draw(mu2))
  xtest <- rbind(draw(mu1), draw(mu2))
  list(
    x = x, y = c(rep(0, n), rep(1, n)),
    xtest = xtest, ytest = c(rep(0, n), rep(1, n))
  )
}
