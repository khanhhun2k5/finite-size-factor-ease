import itertools
import sys

import numpy as np
import pandas as pd
from scipy.stats import linregress, t

from fease import kernels as K
from fease.common import Timer, generator, run_parallel, save_summary, save_table, tail_count
from fease.limit import LimitCurve

SEED = 20261202
SIZES = (5, 10, 20, 60)
LENGTHS = (1201, 2103, 20000)
DFS = (3, 5)
SPREADS = ("equal", "varied")
REPEATS = 300


def design(p, loading_kind, scale_kind):
    rng = generator(SEED, 1, p)
    loadings, scales = rng.uniform(0.5, 1.5, p), rng.uniform(0.7, 1.3, p)
    return (loadings if loading_kind == "varied" else np.ones(p), scales if scale_kind == "varied" else np.ones(p))


def replicate(p, n, df, loading_kind, scale_kind, start, stop):
    loadings, scales = design(p, loading_kind, scale_kind)
    k = tail_count(n)
    ones = np.ones(n, dtype=np.int64)
    known, estimated = np.zeros((p, p)), np.zeros((p, p))
    squares = np.zeros(2)
    alignment = 0.0
    codes = (p, n, int(df), SPREADS.index(loading_kind), SPREADS.index(scale_kind))
    for repeat in range(start, stop):
        rng = generator(SEED, 2, *codes, repeat)
        data = rng.standard_t(df, (n, 1)) * loadings + rng.standard_t(df, (n, p)) * scales
        data -= data.mean(axis=0)
        first = K.psi_matrix(K.project_out(data, loadings), k)
        residual, vector = K.pca_residual(data, ones)
        second = K.psi_matrix(residual, k)
        known += first
        estimated += second
        squares += [np.nanmean(first) ** 2, np.nanmean(second) ** 2]
        alignment += abs(vector @ loadings) / np.linalg.norm(loadings)
    return codes, known, estimated, squares, alignment


def summarize(configuration, known, estimated, squares, alignment, repeats, curve):
    p, n, df, loading_kind, scale_kind = configuration
    loadings, scales = design(p, loading_kind, scale_kind)
    quantile = t.isf(tail_count(n) / n, df)
    ratio = quantile * np.outer(scales * loadings, loadings / scales) / (loadings @ loadings)
    mask = ~np.eye(p, dtype=bool)
    predicted = curve(ratio[mask])
    heterogeneous = "varied" in (loading_kind, scale_kind)
    rows, pairs = [], []
    for position, (label, total) in enumerate((("known", known), ("estimated", estimated))):
        observed = total[mask] / repeats
        gap = observed - predicted
        error = np.sqrt(max(squares[position] / repeats - observed.mean() ** 2, 0) / (repeats - 1))
        fit = linregress(predicted, observed) if heterogeneous else None
        rows.append(dict(p=p, n=n, df=df, loadings=loading_kind, scales=scale_kind, vector=label, quantile=quantile,
                         mean_ratio=ratio[mask].mean(), observed=observed.mean(), observed_se=error,
                         predicted=predicted.mean(), mean_gap=gap.mean(), mae=np.abs(gap).mean(),
                         slope=fit.slope if fit else np.nan, intercept=fit.intercept if fit else np.nan,
                         correlation=fit.rvalue if fit else np.nan, alignment=alignment / repeats))
        if heterogeneous and loading_kind == scale_kind:
            pairs.append(pd.DataFrame(dict(p=p, n=n, df=df, vector=label, ratio=ratio[mask], predicted=predicted,
                                           observed=observed)))
    return rows, pairs


def main(repeats=REPEATS, lengths=LENGTHS, sizes=SIZES):
    configurations = list(itertools.product(sizes, lengths, DFS, SPREADS, SPREADS))
    with Timer() as timer:
        tasks = []
        for configuration in sorted(configurations, key=lambda c: -c[0] * c[1]):
            step = max(1, min(repeats, int(3e7 / (configuration[0] * configuration[1]))))
            tasks += [(*configuration, s, min(s + step, repeats)) for s in range(0, repeats, step)]
        collected = {}
        for codes, known, estimated, squares, alignment in run_parallel(replicate, tasks):
            store = collected.setdefault(codes, [0, 0, 0, 0])
            for position, value in enumerate((known, estimated, squares, alignment)):
                store[position] = store[position] + value
        curves = {df: LimitCurve(df) for df in DFS}
        rows, pairs = [], []
        for configuration in configurations:
            p, n, df, loading_kind, scale_kind = configuration
            store = collected[(p, n, df, SPREADS.index(loading_kind), SPREADS.index(scale_kind))]
            new_rows, new_pairs = summarize(configuration, *store, repeats, curves[df])
            rows += new_rows
            pairs += new_pairs
        table = pd.DataFrame(rows)
        save_table(table, "e2_summary")
        save_table(pd.concat(pairs), "e2_pairs")
    large = table[table.p >= 20]
    varied = large[large.slope.notna()]
    save_summary("e2_summary", {
        "configurations": len(table), "large_p_configurations": len(large),
        "slope_configurations": len(varied), "slope_inside": int(varied.slope.between(0.9, 1.1).sum()),
        "mae_inside": int((large.mae <= 0.02).sum()), "max_mae_large_p": float(large.mae.max()),
        "slope_inside_by": {f"{v}_p{p}_df{d}": f"{int(g.slope.between(0.9, 1.1).sum())}/{len(g)}"
                            for (v, p, d), g in varied.groupby(["vector", "p", "df"])},
        "slope_range_by": {f"{v}_p{p}_df{d}": [g.slope.min(), g.slope.max()]
                           for (v, p, d), g in varied.groupby(["vector", "p", "df"])},
        "seconds": timer.seconds})


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        main(6, (1201,), (5, 20))
    else:
        main()
