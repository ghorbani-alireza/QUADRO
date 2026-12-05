\name{QUADRO}
\alias{QUADRO}
\title{Fit the QUADRO classifier}
\usage{
QUADRO(x, y, xtest = NULL, ytest = NULL, lambda1 = 0,
  lambda2 = 0, Dist = "unknown", quadro0 = 0, para = NULL)
}
\arguments{
  \item{x}{Numeric matrix of training predictors.}
  \item{y}{Training labels coded as 0/1 or 1/2.}
  \item{xtest}{Optional test predictors.}
  \item{ytest}{Optional test labels.}
  \item{lambda1}{Quadratic penalty.}
  \item{lambda2}{Linear penalty.}
  \item{Dist}{Distribution family: \code{"Normal"}, \code{"t"}, or \code{"unknown"}.}
  \item{quadro0}{If non-zero, use Gaussian sample moments.}
  \item{para}{Optional parameter list.}
}
\value{An object of class \code{"quadro"}.}
\description{
Independent R implementation of the sparse quadratic Rayleigh optimization
method introduced by Fan et al. (2015).
}
\examples{
set.seed(1)
sim <- simulate_quadro_data(n = 40, p = 5, s0 = 2)
fit <- QUADRO(sim$x, sim$y, sim$xtest, sim$ytest)
mean(predict(fit, sim$xtest) != sim$ytest)
}
