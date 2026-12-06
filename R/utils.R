# Internal numerical helpers shared by the QUADRO R package.

soft_threshold <- function(z, penalty) {
  sign(z) * pmax(abs(z) - penalty, 0)
}

symmetrize <- function(A) {
  (A + t(A)) / 2
}

rms <- function(x) sqrt(sum(x * x))

# Population-standardisation that matches the Python implementation
# (divide by the population standard deviation, not the sample one).
standardize_fit <- function(X, center = TRUE, scale = TRUE) {
  X <- as.matrix(X)
  n <- nrow(X)
  means <- if (center) colMeans(X) else rep(0, ncol(X))
  if (scale) {
    sds <- sqrt(colMeans((X - rep(means, each = n))^2))
    sds[!is.finite(sds) | sds <= 0] <- 1
  } else {
    sds <- rep(1, ncol(X))
  }
  list(center = means, scale = sds)
}

standardize_apply <- function(X, transformer) {
  X <- as.matrix(X)
  if (ncol(X) != length(transformer$center)) {
    stop("newdata has a different number of columns than the training data")
  }
  sweep(sweep(X, 2, transformer$center, "-"), 2, transformer$scale, "/")
}

# Matrix-free conjugate gradient with an optional diagonal preconditioner.
cg_solve <- function(matvec, b, x0 = NULL, precond = NULL,
                     tol = 1e-7, max_iter = NULL) {
  n <- length(b)
  if (is.null(max_iter)) {
    max_iter <- max(1000, 10 * n)
  }
  x <- if (is.null(x0)) numeric(n) else as.numeric(x0)
  r <- b - matvec(x)
  z <- if (is.null(precond)) r else precond(r)
  p <- z
  rz <- sum(r * z)
  bnorm <- sqrt(sum(b * b))
  if (!is.finite(bnorm) || bnorm == 0) {
    return(x)
  }
  for (iter in seq_len(max_iter)) {
    Ap <- matvec(p)
    curvature <- sum(p * Ap)
    if (!is.finite(curvature) || curvature <= 0) {
      break
    }
    alpha <- rz / curvature
    x <- x + alpha * p
    r <- r - alpha * Ap
    if (sqrt(sum(r * r)) <= tol * bnorm) {
      break
    }
    z <- if (is.null(precond)) r else precond(r)
    rz_new <- sum(r * z)
    if (!is.finite(rz_new) || rz == 0) {
      break
    }
    beta <- rz_new / rz
    p <- z + beta * p
    rz <- rz_new
  }
  x
}

# Largest eigenvalue of a symmetric matrix-free operator by power iteration.
power_iteration <- function(matvec, n, max_iter = 200, tol = 1e-8) {
  x <- sin(seq_len(n) * 0.7) + 1
  x <- x / sqrt(sum(x * x))
  lambda <- 0
  for (iter in seq_len(max_iter)) {
    y <- matvec(x)
    lambda_new <- sum(x * y)
    if (is.finite(lambda_new) &&
        abs(lambda_new - lambda) <= tol * max(1, abs(lambda_new))) {
      lambda <- lambda_new
      break
    }
    lambda <- lambda_new
    norm_y <- sqrt(sum(y * y))
    if (!is.finite(norm_y) || norm_y == 0) {
      break
    }
    x <- y / norm_y
  }
  lambda
}
