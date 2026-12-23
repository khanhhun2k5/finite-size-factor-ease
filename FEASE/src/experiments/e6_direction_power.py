import itertools
import sys

import numpy as np
import pandas as pd

from fease import kernels as K
from fease.common import BLOCK, Timer, generator, run_parallel, save_summary, save_table, tail_count
from fease.data import load_panels

SEED = 20261206
EFFECTS = (0.0, 0.3, 0.5, 0.8)
STRENGTHS = (0.0, 0.2)
METHODS = ("oracle", "loo")
LENGTH, SIZE, DF, LOADING, EDGES = 2103, 60, 5, 0.8, 10


def max_statistics(estimate, draws):
    error = draws.std(axis=0, ddof=1)
    maxima = np.abs((draws - estimate.astype(np.float32)) / error).max(axis=1)
    return error, maxima


def simulate_panel(rng, effect, strength):
    shocks = rng.standard_t(DF, (LENGTH, SIZE))
    nodes = rng.permutation(SIZE)[:2 * EDGES].reshape(2, EDGES)
    shocks[:, nodes[1]] += effect * shocks[:, nodes[0]]
    scale = np.exp(strength * rng.standard_normal(LENGTH))[:, None]
    return scale * shocks, scale * LOADING * rng.standard_t(DF, (LENGTH, 1)), nodes


def calibrate(effect, strength, method, repeat, draws):
    rng = generator(SEED, 1, int(10 * effect), int(10 * strength), repeat)
    system, factor, nodes = simulate_panel(rng, effect, strength)
    refit = method == "loo"
    uniforms = rng.random((draws, LENGTH // BLOCK + 1))
    estimate, samples = K.bootstrap_asymmetry(system + factor if refit else system, refit, tail_count(LENGTH), BLOCK, uniforms)
    error, maxima = max_statistics(estimate, samples)
    critical = np.quantile(maxima, 0.95)
    rejected = np.abs(estimate) > critical * error
    signed = np.zeros((SIZE, SIZE))
    upper = np.triu_indices(SIZE, 1)
    signed[upper] = np.where(rejected, np.sign(estimate), 0)
    signed -= signed.T
    detected = signed[nodes[0], nodes[1]] > 0
    is_edge = np.zeros((SIZE, SIZE), dtype=bool)
    if effect > 0:
        is_edge[nodes[0], nodes[1]] = is_edge[nodes[1], nodes[0]] = True
    full = np.zeros((SIZE, SIZE))
    full[upper] = estimate
    full -= full.T
    return rejected[~is_edge[upper]].any(), detected.mean(), detected.any(), critical * np.median(error), full[nodes[0], nodes[1]].mean()


def real_chunk(data, refit, chunk, draws):
    uniforms = generator(SEED, 2, int(refit), chunk).random((draws, len(data) // BLOCK + 1))
    return K.bootstrap_asymmetry(data, refit, tail_count(len(data)), BLOCK, uniforms)


def adjusted_holm(values):
    order = np.argsort(values)
    scaled = values[order] * np.arange(len(values), 0, -1)
    out = np.empty(len(values))
    out[order] = np.minimum(np.maximum.accumulate(scaled), 1)
    return out


def adjusted_bh(values):
    order = np.argsort(values)[::-1]
    scaled = values[order] * len(values) / np.arange(len(values), 0, -1)
    out = np.empty(len(values))
    out[order] = np.minimum(np.minimum.accumulate(scaled), 1)
    return out


def real_family(data, symbols, method, chunks, size):
    parts = run_parallel(real_chunk, [(data, method == "loo", c, size) for c in range(chunks)], 6)
    estimate, draws = parts[0][0], np.concatenate([part[1] for part in parts])
    error, maxima = max_statistics(estimate, draws)
    total = len(draws)
    ratio = np.abs(estimate) / error
    exceed = (np.abs(draws - estimate.astype(np.float32)) >= np.abs(estimate).astype(np.float32)).sum(axis=0)
    values = (1 + exceed) / (total + 1)
    critical = np.quantile(maxima, 0.95)
    upper = np.triu_indices(len(symbols), 1)
    table = pd.DataFrame(dict(method=method, stock_i=symbols[upper[0]], stock_j=symbols[upper[1]], d=estimate,
                              se=error, half_width=critical * error, p_value=values, holm=adjusted_holm(values),
                              bh=adjusted_bh(values),
                              p_max=(1 + (maxima[None, :] >= ratio[:, None]).sum(axis=1)) / (total + 1)))
    summary = dict(method=method, draws=total, critical=critical, median_half_width=float(table.half_width.median()),
                   half_width_range=[table.half_width.min(), table.half_width.max()], max_abs_d=table.d.abs().max(),
                   floor=1 / (total + 1), pairs_at_floor=int((exceed == 0).sum()),
                   rejected_max=int((table.p_max <= 0.05).sum()), rejected_holm=int((table.holm <= 0.05).sum()),
                   rejected_bh=int((table.bh <= 0.05).sum()), smallest_holm=table.holm.min(),
                   smallest_p_max=table.p_max.min())
    return table, summary


def main(null_repeats=500, power_repeats=200, draws=999, chunks=40, chunk_size=1000):
    panels = load_panels()
    with Timer() as timer:
        real = [real_family(panels["innovations"], panels["symbols"], method, chunks, chunk_size)
                for method in ("raw", "loo")]
        save_table(pd.concat([table for table, _ in real]), "e6_real")
        save_summary("e6_real", [summary for _, summary in real])
        cells = list(itertools.product(EFFECTS, STRENGTHS, METHODS))
        tasks = [(*cell, r, draws) for cell in cells
                 for r in range(null_repeats if cell[0] == 0 else power_repeats)]
        outcomes = np.array(run_parallel(calibrate, tasks), dtype=float)
        keys = np.array([cells.index(task[:3]) for task in tasks])
        rows = []
        for c, (effect, strength, method) in enumerate(cells):
            block = outcomes[keys == c]
            mean, error = block.mean(axis=0), block.std(axis=0, ddof=1) / np.sqrt(len(block))
            rows.append(dict(effect=effect, strength=strength, method=method, repeats=len(block), family_error=mean[0],
                             family_error_se=error[0], power=mean[1] if effect else np.nan,
                             power_se=error[1] if effect else np.nan, any_power=mean[2] if effect else np.nan,
                             half_width=mean[3], mean_d=mean[4] if effect else np.nan))
        save_table(pd.DataFrame(rows), "e6_calibration")
    save_summary("e6_summary", {"seconds": timer.seconds, "real": [summary for _, summary in real],
                                "calibration": rows})


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        main(6, 6, 59, 2, 50)
    else:
        main()
