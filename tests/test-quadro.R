library(QUADRO)

set.seed(1)
sim <- simulate_quadro_data(n = 40, p = 5, s0 = 2, rho = 0.3, seed = 1)
stopifnot(is.matrix(sim$x), ncol(sim$x) == 5, nrow(sim$x) == 80)

fit <- suppressWarnings(quadro(
  sim$x, sim$y,
  lambda_quadratic = 0.1, lambda_linear = 0.1, max_iter = 200
))
pred <- predict(fit, sim$xtest)
stopifnot(length(pred) == length(sim$ytest), all(pred %in% c(0, 1)))

probability <- predict(fit, sim$xtest, type = "prob")
stopifnot(is.matrix(probability), ncol(probability) == 2,
          all(probability >= 0), all(probability <= 1))

score <- predict(fit, sim$xtest, type = "score")
stopifnot(length(score) == length(sim$ytest), all(is.finite(score)))

gaussian <- suppressWarnings(quadro(
  sim$x, sim$y, robust = FALSE, gamma = 0, max_iter = 200
))
stopifnot(length(predict(gaussian, sim$xtest)) == length(sim$ytest))

alm <- suppressWarnings(quadro(
  sim$x, sim$y, solver = "linearized_alm", max_iter = 30
))
stopifnot(length(predict(alm, sim$xtest)) == length(sim$ytest))

# Labels other than 0/1 must be preserved by predict().
labels <- ifelse(sim$y == 0, "control", "case")
fit_labels <- suppressWarnings(quadro(
  sim$x, labels, lambda_quadratic = 0.1, lambda_linear = 0.1, max_iter = 200
))
stopifnot(all(predict(fit_labels, sim$xtest) %in% c("control", "case")))

# Low-level pieces.
moments1 <- quadro_moments(sim$x[sim$y == 0, ])
moments2 <- quadro_moments(sim$x[sim$y == 1, ])
stopifnot(length(moments1$mean) == 5, all(dim(moments1$covariance) == c(5, 5)))

core <- suppressWarnings(quadro_core(
  moments1$mean, moments2$mean, moments1$covariance, moments2$covariance,
  gamma = 0, kappa = 1, max_iter = 20
))
stopifnot(all(dim(core$omega) == c(5, 5)), length(core$delta) == 5)
