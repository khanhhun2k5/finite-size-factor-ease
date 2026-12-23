import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.signal import lfilter

from fease import kernels as K
from fease.common import (BLOCK, Timer, generator, percentile_interval, run_parallel, save_summary, save_table,
                          tail_count)
from fease.data import load_panels

SEED = 20261205
STRENGTHS = (0.0, 0.1, 0.2, 0.3, 0.4)
FORMS = ("independent", "persistent")
LENGTH, SIZE, DF, LOADING = 2103, 60, 5, 0.8
ADJUSTED_STRENGTHS = (0.0, 0.2)
TOP = 50


def log_volatility(rng, form, n):
    noise = rng.standard_normal(n + 500)
    if form == "persistent":
        noise = lfilter([np.sqrt(1 - 0.95 ** 2)], [1, -0.95], noise)
    return noise[-n:]


def pair_statistics(psi, sectors):
    upper = np.triu_indices(len(psi), 1)
    strength = ((psi + psi.T) / 2)[upper]
    same = (sectors[:, None] == sectors[None, :])[upper]
    asymmetry = np.abs((psi - psi.T)[upper])
    top = np.argsort(-strength, kind="stable")[:TOP]
    return np.array([strength.mean(), strength[same].mean(), strength[~same].mean(), same[top].sum(), asymmetry.mean(),
                     asymmetry.max()])


STATISTICS = ("psi", "psi_same_sector", "psi_other_sector", "same_sector_top50", "mean_abs_d", "max_abs_d")


def simulate_volatility(form, strength, repeat):
    rng = generator(SEED, 1, FORMS.index(form), int(100 * strength), repeat)
    scale = np.exp(strength * log_volatility(rng, form, LENGTH))[:, None]
    shocks = rng.standard_t(DF, (LENGTH, SIZE))
    data = scale * (LOADING * rng.standard_t(DF, (LENGTH, 1)) + shocks)
    ones, k = np.ones(LENGTH, dtype=np.int64), tail_count(LENGTH)
    residual = K.loo_residual(data, ones)
    adjusted = np.nan
    if strength in ADJUSTED_STRENGTHS:
        adjusted = np.nanmean(K.dispersion_adjusted_matrices(residual, ones, k)[0])
    return np.nanmean(K.psi_matrix(scale * shocks, k)), np.nanmean(K.psi_matrix(residual, k)), adjusted


def dispersion(residual):
    return np.abs(residual / residual.std(axis=0)).mean(axis=1)


def shrunk_dispersion(residual):
    absolute = np.abs(residual / residual.std(axis=0))
    level = np.log(absolute.mean(axis=1))
    noise = (absolute.var(axis=1, ddof=1) / absolute.shape[1] / absolute.mean(axis=1) ** 2).mean()
    signal_share = max(0.0, 1 - noise / level.var(ddof=1))
    return np.exp(level.mean() + np.sqrt(signal_share) * (level - level.mean())), signal_share, level.std(ddof=1)


def null_panel(residual, scale, df, kind, repeat):
    rng = generator(SEED, 2, ("raw", "shrunk").index(kind), repeat)
    n, p = residual.shape
    ones = np.ones(n, dtype=np.int64)
    data = scale[:, None] * (LOADING * rng.standard_t(df, (n, 1)) + rng.standard_t(df, (n, p)))
    return np.nanmean(K.psi_matrix(K.loo_residual(data, ones), tail_count(n)))


def real_bootstrap(data, sectors, draw):
    n = len(data)
    weights = K.block_weights(n, BLOCK, generator(SEED, 3, draw).random(n // BLOCK + 1))
    return real_statistics(data, sectors, weights)


def real_statistics(data, sectors, weights):
    k = tail_count(weights.sum())
    residual = K.loo_residual(data, weights)
    residual = K.standardize(residual, weights)
    before = K.weighted_psi(residual, weights, k)
    after = K.dispersion_adjusted_matrices(residual, weights, k)[0]
    return np.stack([pair_statistics(before, sectors), pair_statistics(after, sectors)])


def main(repeats=200, draws=999):
    panels = load_panels()
    data, sectors = panels["innovations"], panels["sectors"]
    ones = np.ones(len(data), dtype=np.int64)
    with Timer() as timer:
        cells = [(form, strength) for form in FORMS for strength in STRENGTHS]
        values = np.array(run_parallel(simulate_volatility, [(*c, r) for c in cells for r in range(repeats)]))
        values = values.reshape(len(cells), repeats, 3)
        rows = []
        for (form, strength), block in zip(cells, values):
            for m, method in enumerate(("oracle", "loo", "loo_adjusted")):
                if not np.isnan(block[:, m]).any():
                    rows.append(dict(form=form, strength=strength, method=method, psi=block[:, m].mean(),
                                     se=block[:, m].std(ddof=1) / np.sqrt(repeats), sd=block[:, m].std(ddof=1)))
        save_table(pd.DataFrame(rows), "e5_simulation")

        residual = K.loo_residual(data, ones)
        shrunk, share, log_sd = shrunk_dispersion(residual)
        adjusted_unit = (residual / residual.std(axis=0) / dispersion(residual)[:, None]).ravel()
        df = float(np.clip(stats.t.fit(adjusted_unit, floc=0)[0], 2.1, 30))
        null_rows = []
        for kind, scale in (("raw", dispersion(residual)), ("shrunk", shrunk)):
            null = np.array(run_parallel(null_panel, [(residual, scale, df, kind, r) for r in range(repeats)]))
            null_rows.append(dict(kind=kind, psi=null.mean(), sd=null.std(ddof=1), low=np.quantile(null, 0.025),
                                  high=np.quantile(null, 0.975)))
        save_table(pd.DataFrame(null_rows), "e5_null")

        point = real_statistics(data, sectors, ones)
        boot = np.array(run_parallel(real_bootstrap, [(data, sectors, b) for b in range(draws)]))
        low, high = percentile_interval(boot)
        table = pd.DataFrame([dict(stage=stage, statistic=name, value=point[s, m], low=low[s, m], high=high[s, m],
                                   boot_mean=boot[:, s, m].mean())
                              for s, stage in enumerate(("before", "after")) for m, name in enumerate(STATISTICS)])
        save_table(table, "e5_real")
    save_summary("e5_summary", {"shock_df": df, "log_dispersion_sd": log_sd, "signal_share": share,
                                "signal_log_sd": log_sd * np.sqrt(share), "psi_before": point[0, 0],
                                "psi_after": point[1, 0], "null": null_rows, "seconds": timer.seconds})


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        main(4, 4)
    else:
        main()
