import numpy as np
import pytest
from scipy import stats

from fease import kernels as K
from fease.limit import LimitCurve

ONES = lambda n: np.ones(n, dtype=np.int64)


def reference_psi(data, k):
    n, p = data.shape
    scores = np.abs(2 * (stats.rankdata(data, axis=0) - 0.5) / n - 1)
    out = np.full((p, p), np.nan)
    for i in range(p):
        order = np.argsort(data[:, i], kind="stable")
        rows = np.r_[order[:k], order[-k:]]
        for j in range(p):
            if i != j:
                out[i, j] = scores[rows, j].mean()
    return out


@pytest.fixture
def panel():
    rng = np.random.default_rng(1)
    return rng.standard_t(3, (400, 1)) + rng.standard_t(3, (400, 7))


def test_psi_matches_reference(panel):
    np.testing.assert_allclose(K.psi_matrix(panel, 9), reference_psi(panel, 9), atol=1e-12)


def test_ties_use_average_ranks(panel):
    rounded = np.round(panel, 1)
    orders = K.column_orders(rounded)
    expected = np.abs(2 * (stats.rankdata(rounded, axis=0) - 0.5) / len(rounded) - 1)
    np.testing.assert_allclose(K.extremeness(rounded, orders, ONES(400)), expected, atol=1e-12)


@pytest.mark.parametrize("method", ["pca", "loo", "score"])
def test_weights_equal_resampled_rows(panel, method):
    rng = np.random.default_rng(2)
    weights = K.block_weights(400, 20, rng.random(20))
    assert weights.sum() == 400
    repeated = np.repeat(np.arange(400), weights)
    resampled = panel[repeated]

    def residual(data, w):
        z = K.standardize(data, w)
        if method == "pca":
            return K.pca_residual(z, w)[0]
        if method == "loo":
            return K.loo_residual(z, w)
        return K.remove_score(z[:, :4], z[:, 4:].copy() @ np.ones(3), w)

    weighted = K.weighted_psi(residual(panel, weights), weights, 9)
    direct = reference_psi(residual(resampled, ONES(400)), 9)
    np.testing.assert_allclose(weighted, direct, atol=1e-9)


def test_loo_matches_least_squares(panel):
    residual = K.loo_residual(panel, ONES(400))
    proxy = panel[:, 1:].mean(axis=1)
    fit = stats.linregress(proxy, panel[:, 0])
    np.testing.assert_allclose(residual[:, 0], panel[:, 0] - fit.intercept - fit.slope * proxy, atol=1e-10)


def test_pca_matches_eigh(panel):
    centered = panel - panel.mean(axis=0)
    vector = np.linalg.eigh(centered.T @ centered)[1][:, -1]
    residual, _ = K.pca_residual(centered, ONES(400))
    np.testing.assert_allclose(residual, centered - np.outer(centered @ vector, vector), atol=1e-7)


def test_bootstrap_asymmetry_matches_direct(panel):
    uniforms = np.random.default_rng(3).random((3, 20))
    estimate, draws = K.bootstrap_asymmetry(panel, True, 9, 20, uniforms)
    upper = np.triu_indices(7, 1)
    direct = reference_psi(K.loo_residual(panel, ONES(400)), 9)
    np.testing.assert_allclose(estimate, (direct - direct.T)[upper], atol=1e-10)
    rows = np.repeat(np.arange(400), K.block_weights(400, 20, uniforms[1]))
    direct = reference_psi(K.loo_residual(panel[rows], ONES(400)), 9)
    np.testing.assert_allclose(draws[1], (direct - direct.T)[upper], atol=1e-6)


def test_dispersion_adjustment_matches_direct(panel):
    psi, pearson, spearman = K.dispersion_adjusted_matrices(panel, ONES(400), 9)
    scale = np.abs(panel[:, [0, 1, 3, 4, 6]]).mean(axis=1)
    pair = panel[:, [2, 5]] / scale[:, None]
    direct = reference_psi(pair, 9)
    assert psi[2, 5] == pytest.approx(direct[0, 1])
    assert psi[5, 2] == pytest.approx(direct[1, 0])
    assert pearson[2, 5] == pytest.approx(stats.pearsonr(*pair.T).statistic)
    assert spearman[2, 5] == pytest.approx(stats.spearmanr(*pair.T).statistic)


def test_ease_orders_symmetric_exposures():
    loads = np.linspace(0.1, 0.9, 8)
    psi = np.outer(loads, loads)
    np.fill_diagonal(psi, np.nan)
    order = K.ease_order(psi, np.zeros((8, 8)))
    assert list(order[:6]) == list(range(6))


def test_limit_curve_endpoints_and_monotonicity():
    curve = LimitCurve(3)
    ratios = np.geomspace(0.01, 100, 60)
    assert curve(0.0) == pytest.approx(0.5, abs=1e-4)
    assert curve(1e4) > 0.999
    assert (np.diff(curve(ratios)) > 0).all()
    assert curve(0.5) == pytest.approx(curve.exact(0.5), abs=2e-4)


def test_limit_curve_matches_monte_carlo():
    rng = np.random.default_rng(4)
    shocks = rng.standard_t(3, 400000)
    overshoots = (1 - rng.random(400000)) ** (-1 / 3)
    simulated = np.abs(2 * stats.t.cdf(shocks - 0.5 * overshoots, 3) - 1)
    assert LimitCurve(3).exact(0.5) == pytest.approx(simulated.mean(), abs=4 * simulated.std() / 632)
