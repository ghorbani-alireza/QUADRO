\name{predict.quadro}
\alias{predict.quadro}
\title{Predict with a fitted QUADRO model}
\usage{
\method{predict}{quadro}(object, newdata, type = c("class", "score"), ...)
}
\arguments{
  \item{object}{A fitted \code{"quadro"} object.}
  \item{newdata}{Numeric matrix of new predictors.}
  \item{type}{Return class labels or scores.}
  \item{...}{Unused.}
}
\value{Predicted labels or the quadratic score.}
\description{Predict class labels or the quadratic score for new observations.}
