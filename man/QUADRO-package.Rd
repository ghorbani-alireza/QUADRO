\name{QUADRO-package}
\alias{QUADRO-package}
\docType{package}
\title{Quadratic Dimension Reduction via Rayleigh Optimization}
\description{
The \pkg{QUADRO} package provides an independent R implementation of the
sparse quadratic classification method introduced by Fan, Feng, and Tong
(2015).  It includes robust elliptical moment estimation, a constrained L1
Rayleigh optimization with two solvers, an analytic classification threshold,
and calibrated probabilities.
}
\details{
The main entry points are \code{\link{quadro}} for fitting and
\code{\link{predict.quadro}} for prediction.  Simulation examples use
\code{\link{simulate_quadro_data}}.
}
\references{
Fan, J., Feng, Y., and Tong, X. (2015). Quadratic dimension reduction via
Rayleigh quotient optimization. \emph{Statistica Sinica}.
}
\keyword{package}
