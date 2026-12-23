import sys

import numpy as np
import pandas as pd

from fease import kernels as K
from fease.common import (BLOCK, Timer, generator, percentile_interval, run_parallel, save_summary, save_table,
                          tail_count)
from fease.data import load_panels

SEED = 20261207
PERIODS = {"2018_2023": ("2018-01-01", "2023-12-31"), "2024_2026": ("2024-01-01", "2026-12-31")}
RESIDUALS = ("one_factor", "sector_factor", "volatility_adjusted")
MEASURES = ("psi", "pearson", "spearman", "pearson_signed", "spearman_signed")
EXPONENTS = (0.30, 0.35, 0.40)
TOP = 50


def sector_residual(residual, sectors, weights):
    out = residual.copy()
    unit = K.standardize(residual, weights)
    for i, sector in enumerate(sectors):
        peers = np.flatnonzero((sectors == sector) & (np.arange(len(sectors)) != i))
        if len(peers):
            out[:, i] = K.remove_score(residual[:, i:i + 1], unit[:, peers].mean(axis=1), weights)[:, 0]
    return out


def strengths(data, sectors, weights, exponent=0.35):
    k = tail_count(weights.sum(), exponent)
    residual = K.standardize(K.loo_residual(data, weights), weights)
    matrices = (K.dependence_matrices(residual, weights, k),
                K.dependence_matrices(sector_residual(residual, sectors, weights), weights, k),
                K.dispersion_adjusted_matrices(residual, weights, k))
    upper = np.triu_indices(data.shape[1], 1)
    out = np.empty((len(RESIDUALS), len(MEASURES), len(upper[0])))
    for r, (psi, pearson, spearman) in enumerate(matrices):
        for m, matrix in enumerate(((psi + psi.T) / 2, np.abs(pearson), np.abs(spearman), pearson, spearman)):
            out[r, m] = matrix[upper]
    return out


def top_pairs(values):
    return np.argsort(-values, axis=-1, kind="stable")[..., :TOP]


def same_sector_counts(values, same):
    return same[top_pairs(values)].sum(axis=-1)


def bootstrap(data, sectors, same, code, draw):
    n = len(data)
    weights = K.block_weights(n, BLOCK, generator(SEED, code, draw).random(n // BLOCK + 1))
    return same_sector_counts(strengths(data, sectors, weights), same)


def main(draws=999):
    panels = load_panels()
    data, sectors, symbols, dates = (panels[key] for key in ("innovations", "sectors", "symbols", "dates"))
    upper = np.triu_indices(len(symbols), 1)
    same = sectors[upper[0]] == sectors[upper[1]]
    rows, difference_rows, pair_rows, estimates, sensitivity = [], [], [], {}, []
    with Timer() as timer:
        for code, (period, (start, stop)) in enumerate(PERIODS.items()):
            window = data[(dates >= start) & (dates <= stop)]
            ones = np.ones(len(window), dtype=np.int64)
            values = estimates[period] = strengths(window, sectors, ones)
            counts = same_sector_counts(values, same)
            boot = np.array(run_parallel(bootstrap, [(window, sectors, same, code, b) for b in range(draws)]))
            low, high = percentile_interval(boot)
            for r, residual in enumerate(RESIDUALS):
                for m, measure in enumerate(MEASURES):
                    rows.append(dict(period=period, dates=len(window), residual=residual, measure=measure,
                                     count=counts[r, m], low=low[r, m], high=high[r, m],
                                     boot_mean=boot[:, r, m].mean()))
                    if m:
                        gap = boot[:, r, 0].astype(float) - boot[:, r, m]
                        bounds = np.quantile(gap, [0.025, 0.975])
                        difference_rows.append(dict(period=period, residual=residual, against=measure,
                                                    difference=int(counts[r, 0]) - int(counts[r, m]),
                                                    low=bounds[0], high=bounds[1]))
                pair_rows.append(pd.DataFrame(dict(period=period, residual=residual, stock_i=symbols[upper[0]],
                                                   stock_j=symbols[upper[1]], same_sector=same,
                                                   **{name: values[r, m] for m, name in enumerate(MEASURES)})))
            for exponent in EXPONENTS:
                varied = same_sector_counts(strengths(window, sectors, ones, exponent), same)
                sensitivity += [dict(period=period, exponent=exponent, residual=residual, count=varied[r, 0])
                                for r, residual in enumerate(RESIDUALS)]
        first, second = estimates.values()
        repeat_rows = []
        for r, residual in enumerate(RESIDUALS):
            for m, measure in enumerate(MEASURES):
                shared = np.intersect1d(top_pairs(first[r, m]), top_pairs(second[r, m]))
                repeat_rows.append(dict(residual=residual, measure=measure, shared=len(shared),
                                        shared_same_sector=int(same[shared].sum()), shared_expected=TOP ** 2 / len(same),
                                        correlation=np.corrcoef(first[r, m], second[r, m])[0, 1],
                                        correlation_same=np.corrcoef(first[r, m][same], second[r, m][same])[0, 1],
                                        correlation_other=np.corrcoef(first[r, m][~same], second[r, m][~same])[0, 1]))
        save_table(pd.DataFrame(rows), "e7_counts")
        save_table(pd.DataFrame(difference_rows), "e7_differences")
        save_table(pd.DataFrame(repeat_rows), "e7_repeatability")
        save_table(pd.concat(pair_rows), "e7_pairs")
        save_table(pd.DataFrame(sensitivity), "e7_sensitivity")
    save_summary("e7_summary", {"expected_same_sector": TOP * same.mean(), "same_sector_pairs": int(same.sum()),
                                "pairs": len(same), "seconds": timer.seconds})


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        main(4)
    else:
        main()
