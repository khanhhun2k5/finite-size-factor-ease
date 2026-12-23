import itertools
import sys

import numpy as np
import pandas as pd
from scipy.stats import t

from fease import kernels as K
from fease.common import Timer, generator, run_parallel, save_summary, save_table

SEED = 20261203
STRUCTURES = ("edge", "dag")
EFFECTS = (0.3, 0.6)
DFS = (3, 5)
SIZES = (5, 10, 20, 60)
TAILS = (1e-2, 1e-3, 1e-4)
METHODS = ("raw", "oracle", "pca_internal", "loo_internal", "pca_external")
OUTSIDE = 60
EXCEEDANCES = 100
REFERENCE_ROWS = 20000
REPEATS = 200


def student(rng, df, shape):
    normal = rng.standard_normal(shape, dtype=np.float32)
    gamma = rng.standard_gamma(df / 2, shape, dtype=np.float32)
    return normal * np.sqrt(np.float32(df / 2) / gamma)


def draw_graph(rng, structure, p, effect):
    coefficients = np.zeros((p, p))
    if structure == "edge":
        source, target = rng.choice(p, 2, replace=False)
        coefficients[source, target] = effect
    else:
        order = rng.permutation(p)
        while not coefficients.any():
            chosen = np.triu(rng.random((p, p)) < 1 / (p - 1), 1)
            coefficients[np.ix_(order, order)] = effect * chosen
    return coefficients


def large_sample_psi(residual, k):
    p = residual.shape[1]
    reference = np.sort(residual[:REFERENCE_ROWS], axis=0)
    psi = np.empty((p, p))
    for i in range(p):
        partition = np.argpartition(residual[:, i], (k, len(residual) - k - 1))
        rows = np.r_[partition[:k], partition[-k:]]
        for j in range(p):
            rank = np.searchsorted(reference[:, j], residual[rows, j], side="right") / len(reference)
            psi[i, j] = np.abs(2 * rank - 1).mean()
    np.fill_diagonal(psi, np.nan)
    return psi


def regress_out(data, proxies):
    centered = proxies - proxies.mean(axis=0, dtype=np.float64).astype(np.float32)
    slopes = (centered * data).mean(axis=0, dtype=np.float64) / (centered ** 2).mean(axis=0, dtype=np.float64)
    return data - slopes.astype(np.float32) * centered


def leading_score(data):
    centered = data - data.mean(axis=0, dtype=np.float64).astype(np.float32)
    vector = K.leading_eigenvector((centered.T @ centered / len(data)).astype(float)).astype(np.float32)
    return centered, centered @ vector, vector


def residual_panels(rng, coefficients, df, n):
    p = len(coefficients)
    factor = student(rng, df, (n, 1))
    system = student(rng, df, (n, p)) @ np.linalg.inv(np.eye(p) - coefficients).astype(np.float32)
    data = system + factor
    yield "raw", data
    yield "oracle", system
    centered, score, vector = leading_score(data)
    yield "pca_internal", centered - np.outer(score, vector)
    proxies = (data.sum(axis=1, keepdims=True) - data) / np.float32(p - 1)
    yield "loo_internal", regress_out(data, proxies)
    _, score, _ = leading_score(factor + student(rng, df, (n, OUTSIDE)))
    yield "pca_external", regress_out(data, score[:, None])


def score_psi(psi, coefficients, jitter):
    p = len(psi)
    edges = coefficients > 0
    ancestors = np.linalg.inv(np.eye(p) - coefficients) - np.eye(p) > 1e-12
    position = np.empty(p)
    position[K.ease_order(psi, jitter)] = np.arange(p)
    source, target = np.nonzero(ancestors)
    upper = np.triu_indices(p, 1)
    both = (psi[upper] > 0.95) & (psi.T[upper] > 0.95)
    return ((psi - psi.T)[edges].mean(), (position[source] > position[target]).mean(), both.mean(),
            psi[~np.eye(p, dtype=bool)].mean())


def replicate(structure, effect, df, p, tail, repeat):
    rng = generator(SEED, STRUCTURES.index(structure), int(10 * effect), df, p, int(-np.log10(tail)), repeat)
    coefficients = draw_graph(rng, structure, p, effect)
    n = int(round(EXCEEDANCES / tail))
    jitter = rng.random((p, p))
    return [score_psi(large_sample_psi(panel, EXCEEDANCES), coefficients, jitter)
            for _, panel in residual_panels(rng, coefficients, df, n)]


def main(repeats=REPEATS, tails=TAILS, sizes=SIZES):
    rows = []
    with Timer() as timer:
        for tail in tails:
            grid = list(itertools.product(STRUCTURES, EFFECTS, DFS, sizes))
            tasks = [(*cell, tail, r) for cell in grid for r in range(repeats)]
            workers = 5 if tail < 5e-4 else 10
            values = np.array(run_parallel(replicate, tasks, workers)).reshape(len(grid), repeats, len(METHODS), 4)
            for cell, block in zip(grid, values):
                structure, effect, df, p = cell
                quantile = t.isf(tail, df)
                for m, method in enumerate(METHODS):
                    mean = block[:, m].mean(axis=0)
                    error = block[:, m].std(axis=0, ddof=1) / np.sqrt(repeats)
                    rows.append(dict(structure=structure, effect=effect, df=df, p=p, tail=tail, ratio=quantile / p,
                                     method=method, theory=0.5 / (1 + effect ** df) if structure == "edge" else np.nan,
                                     asymmetry=mean[0], asymmetry_se=error[0], reversal=mean[1], reversal_se=error[1],
                                     flagged=mean[2], flagged_se=error[2], psi=mean[3]))
            save_table(pd.DataFrame(rows), "e3_direction")
    table = pd.DataFrame(rows)
    verdict = {}
    for (structure, effect, df, method), group in table.groupby(["structure", "effect", "df", "method"]):
        group = group.sort_values("ratio")
        drift = group.asymmetry - group.asymmetry.iloc[0]
        verdict[f"{structure}_b{effect}_df{df}_{method}"] = dict(
            first=group.asymmetry.iloc[0], last=group.asymmetry.iloc[-1], max_drift=drift.abs().max(),
            stable=bool((drift.abs() <= 0.05).all()),
            rank_correlation=group.ratio.corr(group.asymmetry, method="spearman"))
    save_summary("e3_summary", {"verdict": verdict, "seconds": timer.seconds})


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        main(3, (1e-2,), (5, 20))
    else:
        main()
