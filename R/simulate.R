#' Simulate data for QUADRO examples
#'
#' Generate two-class data with a shared compound-symmetry covariance matrix.
#' The second class has a mean shift in the first \code{s0} predictors.  The
#' covariance has unit variances and common correlation \code{rho}; the
#' \code{"t"} option scales the Gaussian draws by a chi-square variate to
#' obtain a multivariate t distribution.
#'
#' @param n Number of observations per class.
#' @param p Number of predictors.
#' @param s0 Number of predictors whose mean differs between classes.
#' @param rho Common pairwise correlation, in
#'   \code{(-1 / (p - 1), 1)}.
#' @param df Degrees of freedom for the t distribution.
#' @param dist Either \code{"normal"} or \code{"t"}.
#' @param seed Random seed.
#' @return A list with \code{x}, \code{y}, \code{xtest}, and \code{ytest}.
#' @export
#' @examples
#' sim <- simulate_quadro_data(n = 30, p = 5, s0 = 2, rho = 0.3, seed = 1)
#' dim(sim$x)
simulate_quadro_data <- function(n = 100, p = 10, s0 = 3, rho = 0.5,
                                 df = 6, dist = c("normal", "t"),
                                 seed = 1) {
  dist <- match.arg(dist)
  n <- as.integer(n)
  p <- as.integer(p)
  s0 <- as.integer(s0)
  if (n < 2 || p < 1) {
    stop("n must be at least 2 and p must be at least 1")
  }
  lower_bound <- if (p > 1) -1 / (p - 1) else -Inf
  if (!is.finite(rho) || rho <= lower_bound || rho >= 1) {
    stop("rho must lie strictly between -1/(p-1) and 1")
  }
  if (dist == "t" && (!is.finite(df) || df <= 0)) {
    stop("df must be positive for the t distribution")
  }

  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv)
  } else {
    NULL
  }
  on.exit({
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)

  mu1 <- rep(0, p)
  mu2 <- rep(0, p)
  s0 <- min(max(s0, 0), p)
  if (s0 > 0) {
    mu2[seq_len(s0)] <- 1
  }

  # Sigma = (1 - rho) I + rho 1 1'.  Applying its square root directly is
  # O(n p) instead of building and factorising a p x p matrix.
  root_a <- sqrt(1 - rho)
  root_b <- (sqrt(1 + (p - 1) * rho) - root_a) / p
  draw <- function(mu, m) {
    epsilon <- matrix(stats::rnorm(m * p), nrow = m, ncol = p)
    values <- root_a * epsilon + root_b * rowSums(epsilon)
    values <- sweep(values, 2, mu, "+")
    if (dist == "t") {
      values <- values / sqrt(stats::rchisq(m, df) / df)
    }
    values
  }

  x <- rbind(draw(mu1, n), draw(mu2, n))
  y <- rep(c(0, 1), each = n)
  xtest <- rbind(draw(mu1, n), draw(mu2, n))
  ytest <- rep(c(0, 1), each = n)
  list(x = x, y = y, xtest = xtest, ytest = ytest)
}
