# QUADRO

**QUADRO** (Quadratic Dimension Reduction via Rayleigh Optimization) is a
sparse quadratic classification method for high-dimensional data.

This repository contains **Python** and **R** implementations of the method.

> This is a recreation of the method introduced by Fan et al. based on the
> algorithm. It is not the authors' original code and is not affiliated with
> the original authors.

**Reference:** Fan, J., Feng, Y., & Tong, X. (2015). *Quadratic dimension
reduction via Rayleigh quotient optimization*. Statistica Sinica.
<https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4712455/>

## Install

### R

```r
install.packages("devtools")
devtools::install_github("ghorbani-alireza/QUADRO")
```

### Python

```bash
pip install "git+https://github.com/ghorbani-alireza/QUADRO.git"
```

With `uv`:

```bash
uv add "quadro @ git+https://github.com/ghorbani-alireza/QUADRO.git"
```

## R usage

```r
library(QUADRO)

sim <- simulate_quadro_data(n = 40, p = 5, s0 = 2, rho = 0.3, seed = 1)
fit <- quadro(sim$x, sim$y, lambda_quadratic = 0.1, lambda_linear = 0.1,
              max_iter = 100)

# Predicted labels
pred <- predict(fit, sim$xtest)

# Calibrated class probabilities
prob <- predict(fit, sim$xtest, type = "prob")

# Decision values (positive => second class)
score <- predict(fit, sim$xtest, type = "score")

# Fit quality
print(fit)
```

The R function mirrors the paper's API: `quadro()` fits robust elliptical moments
and the sparse Rayleigh optimization; `predict()` returns labels, probabilities,
or decision values. `quadro_core()` and `quadro_moments()` expose the low-level
optimization and moment estimation, and `simulate_quadro_data()` generates
two-class examples.

## Python usage

```python
import numpy as np
from quadro import QUADROClassifier

rng = np.random.default_rng(1)
X = rng.normal(size=(200, 8))
y = (X[:, 0] ** 2 + X[:, 1] - X[:, 2] > 0).astype(int)

model = QUADROClassifier(lambda_quadratic=0.1, lambda_linear=0.1)
model.fit(X, y)
print(model.predict(X[:5]))
print(model.predict_proba(X[:5]))
```

The estimator follows the scikit-learn API and supports the Gaussian model
(`robust=False, gamma=0`) and the elliptical model with robust moments
(`robust=True`). Two solvers are available: `solver="admm"` and
`solver="linearized_alm"`.

## Repository layout

- `R/`, `man/`, `DESCRIPTION`, `NAMESPACE`: R package.
- `quadro/`: Python package.
- `pyproject.toml`: Python packaging configuration.
- `private/`: local-only archives, ignored by Git.
## License

MIT. The method and its published algorithm are credited to Fan et al. (2015).
