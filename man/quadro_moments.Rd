\name{quadro_moments}
\alias{quadro_moments}
\title{Estimate class moments for QUADRO}
\usage{
quadro_moments(x, y, Dist = "unknown", quadro0 = 0, para = NULL)
}
\arguments{
  \item{x}{Numeric matrix of predictors.}
  \item{y}{Class labels coded as 0/1 or 1/2.}
  \item{Dist}{Distribution family.}
  \item{quadro0}{If non-zero, use Gaussian sample moments.}
  \item{para}{Optional parameter list.}
}
\value{A list of class means, covariances, sample sizes, and kurtosis.}
\description{Estimate Gaussian or robust class moments for QUADRO.}
