import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.stats import t


class LimitCurve:
    def __init__(self, df, nodes=600):
        self.df = df
        points, weights = np.polynomial.legendre.leggauss(nodes)
        probabilities = (points + 1) / 2
        self.weights = weights / 2
        self.shocks = t.ppf(probabilities, df)
        self.overshoots = (1 - probabilities) ** (-1 / df)
        grid = np.concatenate([[0.0], np.geomspace(1e-4, 1e4, 500)])
        self.interpolator = PchipInterpolator(np.log1p(grid * 100), [self.exact(x) for x in grid])

    def exact(self, ratio):
        shifted = self.shocks[:, None] - ratio * self.overshoots[None, :]
        response = np.abs(2 * t.cdf(shifted, self.df) - 1)
        return float(self.weights @ response @ self.weights)

    def __call__(self, ratio):
        ratio = np.clip(np.asarray(ratio, dtype=float), 0, 1e4)
        return self.interpolator(np.log1p(ratio * 100))
