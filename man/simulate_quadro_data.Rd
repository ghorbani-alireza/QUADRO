\name{simulate_quadro_data}
\alias{simulate_quadro_data}
\title{Simulate data for QUADRO examples}
\usage{
simulate_quadro_data(n = 100, p = 10, s0 = 3, rho = 0.5,
  df = 6, dist = c("normal", "t"), seed = 1)
}
\arguments{
  \item{n}{Number of observations per class.}
  \item{p}{Number of predictors.}
  \item{s0}{Number of non-zero mean differences.}
  \item{rho}{Pairwise correlation.}
  \item{df}{Degrees of freedom for the t distribution.}
  \item{dist}{Distribution: \code{"normal"} or \code{"t"}.}
  \item{seed}{Random seed.}
}
\value{A list with \code{x}, \code{y}, \code{xtest}, and \code{ytest}.}
\description{Generate two-class data with a shared covariance matrix.}
