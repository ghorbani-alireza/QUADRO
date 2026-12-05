"""Smoke tests for the standalone QUADRO package."""

import numpy as np

from quadro import QUADROClassifier


def test_quadro_fits_and_predicts():
    rng = np.random.default_rng(7)
    X = np.vstack([rng.normal(-0.5, 1.0, size=(40, 4)),
                   rng.normal(0.5, 1.0, size=(40, 4))])
    y = np.repeat([0, 1], 40)
    model = QUADROClassifier(
        lambda_quadratic=0.1, lambda_linear=0.1, max_iter=50
    ).fit(X, y)
    assert model.predict(X).shape == (80,)
    assert model.predict_proba(X).shape == (80, 2)
