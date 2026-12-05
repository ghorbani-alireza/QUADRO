\name{quadro_core}
\alias{quadro_core}
\title{QUADRO core optimization}
\usage{
quadro_core(mu1, mu2, Sigma1, Sigma2, para)
}
\arguments{
  \item{mu1, mu2}{Class mean vectors.}
  \item{Sigma1, Sigma2}{Class covariance matrices.}
  \item{para}{Parameter list.}
}
\value{A list with the quadratic weights, linear weights, and diagnostics.}
\description{Solve the constrained sparse Rayleigh-quotient problem.}
