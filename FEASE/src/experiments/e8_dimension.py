import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from fease import kernels as K
from fease.common import (BLOCK, Timer, generator, percentile_interval, run_parallel, save_summary, save_table,
                          tail_count)
from fease.data import load_panels

SEED = 20261208
SIZES = (20, 40, 60, 80)
METHODS = ("raw", "pca", "loo")
QUINTILES = 5


def loadings(data, weights):
    unit = K.standardize(data, weights)
    moment = K.second_moment(unit, weights)
    vector = K.leading_eigenvector(moment)
    return vector * np.sqrt(vector @ moment @ vector)


def draw_subsets(loading, count):
    groups = np.array_split(np.argsort(loading), QUINTILES)
    out = {}
    for size in SIZES:
        rng = generator(SEED, 1, size)
        out[size] = np.array([np.sort(np.concatenate([rng.choice(g, size // QUINTILES, replace=False) for g in groups]))
                              for _ in range(count)])
    return out


def rank_agreement(psi, loading, jitter):
    p = len(psi)
    order = K.ease_order(psi, jitter[:p, :p])
    return np.corrcoef(rankdata(loading[order]), np.arange(p))[0, 1]


def agreement(first, second, subsets, first_weights, second_weights, jitter):
    loading = loadings(first, first_weights)
    unit = K.standardize(second, second_weights)
    k = tail_count(second_weights.sum())
    raw = K.weighted_psi(unit, second_weights, k)
    values = np.empty((len(SIZES), len(METHODS)))
    spread = np.empty(len(SIZES))
    for s, size in enumerate(SIZES):
        results = []
        for members in subsets[size]:
            inner = np.ascontiguousarray(unit[:, members])
            matrices = (np.ascontiguousarray(raw[np.ix_(members, members)]),
                        K.weighted_psi(K.pca_residual(inner, second_weights)[0], second_weights, k),
                        K.weighted_psi(K.loo_residual(inner, second_weights), second_weights, k))
            results.append([rank_agreement(m, loading[members], jitter) for m in matrices])
        values[s] = np.mean(results, axis=0)
        spread[s] = np.mean([loading[m].std() for m in subsets[size]])
    return values, spread


def bootstrap(first, second, subsets, draw):
    rng = generator(SEED, 2, draw)
    weights = [K.block_weights(len(x), BLOCK, rng.random(len(x) // BLOCK + 1)) for x in (first, second)]
    return agreement(first, second, subsets, *weights, rng.random((max(SIZES), max(SIZES))))[0]


def analyse(data, count, draws):
    half = len(data) // 2
    first, second = data[:half].copy(), data[half:].copy()
    ones = [np.ones(len(x), dtype=np.int64) for x in (first, second)]
    full = loadings(first, ones[0]), loadings(second, ones[1])
    subsets = draw_subsets(full[0], count)
    jitter = generator(SEED, 3).random((max(SIZES), max(SIZES)))
    point, spread = agreement(first, second, subsets, *ones, jitter)
    boot = np.array(run_parallel(bootstrap, [(first, second, subsets, b) for b in range(draws)]))
    low, high = percentile_interval(boot)
    table = pd.DataFrame([dict(p=size, method=method, spearman=point[s, m], low=low[s, m], high=high[s, m],
                               basic_low=2 * point[s, m] - high[s, m], basic_high=2 * point[s, m] - low[s, m],
                               boot_mean=boot[:, s, m].mean(), null_se=1 / np.sqrt(size - 1), loading_sd=spread[s])
                          for s, size in enumerate(SIZES) for m, method in enumerate(METHODS)])
    change_low, change_high = percentile_interval(boot[:, -1] - boot[:, 0])
    k = tail_count(len(second))
    return table, {
        "assets": data.shape[1], "halves": [len(first), len(second)], "k": k,
        "loading_stability": float(np.corrcoef(*full)[0, 1]),
        "change_80_minus_20": {m: dict(value=point[-1, i] - point[0, i], low=change_low[i], high=change_high[i])
                               for i, m in enumerate(METHODS)},
        "selection_margin_bound_p60": 1 / 116, "coefficient_error": float(np.sqrt(1 / 12 / (2 * k)))}


def main(count=200, draws=999, sensitivity_draws=299):
    panels = load_panels()
    data, symbols = panels["wide_innovations"], panels["wide_symbols"]
    with Timer() as timer:
        table, summary = analyse(data, count, draws)
        save_table(table, "e8_dimension")
        reduced, reduced_summary = analyse(data[:, symbols != "HNG"], count, sensitivity_draws)
        save_table(reduced, "e8_without_HNG")
    save_summary("e8_summary", {"main": summary, "without_HNG": reduced_summary, "seconds": timer.seconds})


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        main(4, 4, 2)
    else:
        main()
