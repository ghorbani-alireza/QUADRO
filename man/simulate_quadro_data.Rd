\name{simulate_quadro_data}
\alias{simulate_quadro_data}
\title{Simulate data for QUADRO examples}
\description{
Generate two-class data with a shared compound-symmetry covariance matrix.
The second class has a mean shift in the first \code{s0} predictors.  The
covariance has unit variances and common correlation \code{rho}; the
\code{"t"} option scales the Gaussian draws by a chi-square variate to obtain
a multivariate t distribution.
}
\usage{
simulate_quadro_data(n = 100, p = 10, s0 = 3, rho = 0.5, df = 6,
  dist = c("normal", "t"), seed = 1)
}
\arguments{
  \item{n}{Number of observations per class.}
  \item{p}{Number of predictors.}
  \item{s0}{Number of predictors whose mean differs between classes.}
  \item{rho}{Common pairwise correlation, in \code{(-1 / (p - 1), 1)}.}
  \item{df}{Degrees of freedom for the t distribution.}
  \item{dist}{Either \code{"normal"} or \code{"t"}.}
  \item{seed}{Random seed.}
}
\value{
A list with \code{x}, \code{y}, \code{xtest}, and \code{ytest}.
}
\examples{
sim <- simulate_quadro_data(n = 30, p = 5, s0 = 2, rho = 0.3, seed = 1)
dim(sim$x)
}
