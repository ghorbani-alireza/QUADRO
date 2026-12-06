\name{quadro_moments}
\alias{quadro_moments}
\title{Estimate class moments for QUADRO}
\description{
Estimate one class's mean vector and covariance matrix.  With
\code{robust = TRUE} the function uses Catoni location/scale estimates and a
Kendall-tau-a correlation matrix, then projects the result onto the positive
semidefinite cone; otherwise it uses the ordinary sample moments.
}
\usage{
quadro_moments(X, robust = TRUE, ridge = 1e-04)
}
\arguments{
  \item{X}{Numeric matrix with observations in rows.}
  \item{robust}{Logical; use the robust elliptical estimates (default
    \code{TRUE}).}
  \item{ridge}{Non-negative ridge added to the covariance diagonal.}
}
\value{
A list with components \code{mean} and \code{covariance}.
}
\examples{
set.seed(1)
X <- matrix(rnorm(100), ncol = 5)
quadro_moments(X)
}
