\name{quadro-methods}
\alias{predict.quadro}
\alias{print.quadro}
\title{Predict from and print a QUADRO classifier}
\description{
S3 methods for objects of class \code{"quadro"}.  \code{predict} returns
predicted labels, calibrated probabilities, or decision values; \code{print}
shows a compact model summary.
}
\usage{
\method{predict}{quadro}(object, newdata, type = c("class", "prob", "score"), ...)

\method{print}{quadro}(x, ...)
}
\arguments{
  \item{object}{A fitted \code{"quadro"} object.}
  \item{newdata}{Numeric matrix of predictors.}
  \item{type}{One of \code{"class"} (default), \code{"prob"}, or
    \code{"score"}.  Scores are decision values; positive values indicate the
    second class level.}
  \item{x}{A fitted \code{"quadro"} object.}
  \item{...}{Ignored.}
}
\value{
For \code{type = "class"}, a vector of predicted class labels.  For
\code{type = "prob"}, a two-column matrix of probabilities.  For
\code{type = "score"}, a numeric vector of decision values.  \code{print}
returns its argument invisibly.
}
\examples{
set.seed(1)
sim <- simulate_quadro_data(n = 40, p = 5, s0 = 2, seed = 1)
fit <- quadro(sim$x, sim$y, max_iter = 100)
predict(fit, sim$xtest, type = "prob")
fit
}
