\name{quadro}
\alias{quadro}
\title{Fit a QUADRO classifier}
\description{
Independent R implementation of the QUADRO method introduced by Fan et al.
(2015).  The function estimates robust elliptical moments, solves the sparse
quadratic Rayleigh problem, chooses the analytic classification threshold, and
calibrates probabilities on the training decision values.
}
\usage{
quadro(x, y, lambda_quadratic = 0.01, lambda_linear = 0.01,
  robust = TRUE, gamma = "auto", kappa = NULL, ridge = 1e-04,
  precision = c("clime", "inverse"), clime_lambda = 0.1, rho = 1,
  max_iter = 2000, tol = 1e-05, standardize = TRUE,
  solver = c("admm", "linearized_alm"))
}
\arguments{
  \item{x}{Numeric matrix of training predictors (observations in rows).}
  \item{y}{Binary class labels (any two distinct values).}
  \item{lambda_quadratic}{Non-negative L1 penalty on the quadratic weights.}
  \item{lambda_linear}{Non-negative L1 penalty on the linear weights.}
  \item{robust}{Logical; use the robust elliptical moment estimates.}
  \item{gamma}{Elliptical tail parameter, or \code{"auto"} to estimate it.}
  \item{kappa}{Weight of the second class relative to the first.  If
    \code{NULL}, the ratio of the class sizes is used.}
  \item{ridge}{Non-negative ridge added to the covariance diagonal.}
  \item{precision}{Either \code{"clime"} or \code{"inverse"}; method used to
    estimate the precision matrix when \code{gamma = "auto"}.}
  \item{clime_lambda}{Regularisation for the CLIME estimate, in \code{[0, 1)}.}
  \item{rho}{ADMM penalty parameter.}
  \item{max_iter}{Maximum number of outer iterations.}
  \item{tol}{Convergence tolerance.}
  \item{standardize}{Logical; standardise the predictors.}
  \item{solver}{Either \code{"admm"} or \code{"linearized_alm"}.}
}
\value{
An object of class \code{"quadro"} with components including
\code{classes}, \code{omega}, \code{delta}, \code{threshold}, and
\code{calibration}.
}
\examples{
set.seed(1)
sim <- simulate_quadro_data(n = 40, p = 5, s0 = 2, seed = 1)
fit <- quadro(sim$x, sim$y, max_iter = 100)
mean(predict(fit, sim$xtest) != sim$ytest)
}
\seealso{
\code{\link{predict.quadro}}, \code{\link{quadro_moments}},
\code{\link{quadro_core}}
}
