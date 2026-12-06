\name{quadro_core}
\alias{quadro_core}
\title{Fit the QUADRO core optimisation}
\description{
Solve the constrained sparse quadratic Rayleigh problem for the quadratic
weight matrix \code{omega} and linear weight vector \code{delta}.
}
\usage{
quadro_core(mu1, mu2, Sigma1, Sigma2, gamma = 0, kappa = 1,
  lambda_quadratic = 0.01, lambda_linear = 0.01, rho = 1,
  max_iter = 2000, tol = 1e-05,
  solver = c("admm", "linearized_alm"))
}
\arguments{
  \item{mu1,mu2}{Numeric class mean vectors.}
  \item{Sigma1,Sigma2}{Numeric class covariance matrices.}
  \item{gamma}{Elliptical tail parameter.}
  \item{kappa}{Weight of the second class relative to the first.}
  \item{lambda_quadratic}{Non-negative L1 penalty on \code{omega}.}
  \item{lambda_linear}{Non-negative L1 penalty on \code{delta}.}
  \item{rho}{ADMM penalty parameter.}
  \item{max_iter}{Maximum number of outer iterations.}
  \item{tol}{Convergence tolerance.}
  \item{solver}{Either \code{"admm"} (default) or \code{"linearized_alm"}.}
}
\value{
A list with \code{omega}, \code{delta}, \code{iterations}, \code{residual},
and \code{converged}.
}
\examples{
set.seed(1)
X <- rbind(matrix(rnorm(50), 10, 5), matrix(rnorm(50, 0.5), 10, 5))
y <- rep(0:1, each = 10)
m1 <- quadro_moments(X[y == 0, ])
m2 <- quadro_moments(X[y == 1, ])
fit <- quadro_core(m1$mean, m2$mean, m1$covariance, m2$covariance,
                   gamma = 0, kappa = 1, max_iter = 50)
dim(fit$omega)
}
