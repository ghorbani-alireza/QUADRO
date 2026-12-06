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

```bash
pip install "git+https://github.com/ghorbani-alireza/QUADRO.git"
```

With `uv`:

```bash
uv add "quadro @ git+https://github.com/ghorbani-alireza/QUADRO.git"
```

## Usage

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

- `quadro/`: Python package.
- `pyproject.toml`: Python packaging configuration.


## License

MIT. The method and its published algorithm are credited to Fan et al. (2015).
