# QUADRO

**QUADRO** (Quadratic Dimension Reduction via Rayleigh Optimization) is a
sparse quadratic classification method for high-dimensional data. This
repository provides independent **Python** and **R** implementations of the
method.

> This is a recreation of the method introduced by Fan et al. based on the
> algorithm. It is not the authors' original MATLAB code and is not affiliated
> with the original authors.

**Reference:** Fan, J., Feng, Y., & Tong, X. (2015). *Quadratic dimension
reduction via Rayleigh quotient optimization*. Statistica Sinica.
<https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4712455/>

## Install

### Python

```bash
pip install "git+https://github.com/ghorbani-alireza/QUADRO.git"
```

With `uv`:

```bash
uv add "quadro @ git+https://github.com/ghorbani-alireza/QUADRO.git"
```

### R

```r
install.packages("devtools")
devtools::install_github("ghorbani-alireza/QUADRO")
```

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

The Python estimator follows the scikit-learn API and supports the Gaussian
model (`robust=False, gamma=0`) and the elliptical model with robust moments
(`robust=True`). Two solvers are available: `solver="admm"` and
`solver="linearized_alm"`.

## R usage

```r
library(QUADRO)

sim <- simulate_quadro_data(n = 100, p = 8, s0 = 2)
fit <- QUADRO(sim$x, sim$y, sim$xtest, sim$ytest)
mean(predict(fit, sim$xtest) != sim$ytest)
```

The R package exposes `QUADRO()`, `quadro_moments()`, `quadro_core()`,
`simulate_quadro_data()`, and an S3 `predict()` method.

## Repository layout

- `quadro/`: Python package.
- `R/`, `man/`, `DESCRIPTION`, `NAMESPACE`: R package.
- `pyproject.toml`: Python packaging configuration.
- `*.rmd`: original study documents retained for reference.

## License

MIT. The method and its published algorithm are credited to Fan et al. (2015).
