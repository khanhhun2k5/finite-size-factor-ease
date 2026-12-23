import sys

import numpy as np
import pandas as pd
from numba import njit
from scipy import stats

from fease import kernels as K
from fease.common import (BLOCK, Timer, generator, percentile_interval, run_parallel, save_summary, save_table,
                          tail_count)
from fease.data import load_panels
from fease.limit import LimitCurve

SEED = 20261204
SIZES = (3, 5, 10, 20, 30)
METHODS = ("pca_internal", "pca_external", "loo_internal", "mean_external")
EXPONENTS = (0.30, 0.35, 0.40)
MAIN = EXPONENTS.index(0.35)
N_SUBSETS = 500
EXCLUDED = {"drop_PNJ_DGC": ("PNJ", "DGC"), "drop_DGC_POW": ("DGC", "POW")}


@njit(cache=True)
def residual_means(residual, orders, weights, ks):
    scores = K.extremeness(residual, orders, weights)
    out = np.empty(ks.size)
    for m in range(ks.size):
        out[m] = K.off_diagonal_mean(K.psi_from_orders(scores, orders, weights, ks[m]))
    return out


@njit(cache=True)
def external_score(data, moment, others):
    block = np.empty((others.size, others.size))
    for a in range(others.size):
        for b in range(others.size):
            block[a, b] = moment[others[a], others[b]]
    combination = np.zeros((data.shape[1], 2))
    vector = K.leading_eigenvector(block)
    for a in range(others.size):
        combination[others[a], 0] = vector[a]
        combination[others[a], 1] = 1 / others.size
    scores = data @ combination
    return scores[:, 0].copy(), scores[:, 1].copy()


@njit(cache=True)
def subset_residuals(data, moment, members, others, weights):
    inner = np.empty((data.shape[0], members.size))
    for a in range(members.size):
        inner[:, a] = data[:, members[a]]
    score, average = external_score(data, moment, others)
    internal, vector = K.pca_residual(inner, weights)
    return (internal, K.remove_score(inner, score, weights), K.loo_residual(inner, weights),
            K.remove_score(inner, average, weights), inner, score, vector)


@njit(cache=True)
def subset_block(data, moment, start_orders, members, others, weights, ks):
    out = np.zeros((4, ks.size))
    parts = subset_residuals(data, moment, members, others, weights)
    initial = np.empty((members.size, data.shape[0]), dtype=np.int64)
    for a in range(members.size):
        initial[a] = start_orders[members[a]]
    out[0] = residual_means(parts[0], K.column_orders(parts[0]), weights, ks)
    out[1] = residual_means(parts[1], K.refined_orders(parts[1], initial), weights, ks)
    out[2] = residual_means(parts[2], K.column_orders(parts[2]), weights, ks)
    out[3] = residual_means(parts[3], K.refined_orders(parts[3], initial), weights, ks)
    return out


def prepare(raw, weights):
    used = weights > 0
    weights = weights[used]
    data = K.standardize(raw[used], weights)
    moment = K.second_moment(data, weights)
    start_orders = K.column_orders(K.pca_residual(data, weights)[0])
    return data, moment, start_orders, weights, np.array([tail_count(weights.sum(), e) for e in EXPONENTS])


def draw_subset(rng, sectors, size):
    names, counts = np.unique(sectors, return_counts=True)
    if size <= 10:
        quota = np.zeros(len(names), dtype=int)
        quota[rng.choice(len(names), size, replace=False)] = 1
    else:
        ideal = size * counts / counts.sum()
        quota = np.floor(ideal).astype(int)
        remainder = ideal - quota
        extra = rng.choice(len(names), size - quota.sum(), replace=False, p=remainder / remainder.sum())
        quota[extra] += 1
    chosen = [rng.choice(np.flatnonzero(sectors == name), q, replace=False) for name, q in zip(names, quota) if q]
    return np.sort(np.concatenate(chosen))


def draw_subsets(sectors, count=N_SUBSETS):
    subsets = {}
    for size in SIZES:
        rng = generator(SEED, 1, size)
        subsets[size] = np.array([draw_subset(rng, sectors, size) for _ in range(count)])
    return subsets


def panel_means(raw, subsets, weights, blocked=None):
    out = np.empty((len(subsets), len(METHODS), len(EXPONENTS)))
    everyone = np.arange(raw.shape[1])
    shared = prepare(raw, weights) if blocked is None else None
    for s, members_list in enumerate(subsets.values()):
        total = np.zeros((len(METHODS), len(EXPONENTS)))
        for members in members_list:
            others = np.setdiff1d(everyone, members)
            local = shared
            if local is None:
                local = prepare(raw, np.where(blocked[:, members].any(axis=1), 0, weights))
            data, moment, start_orders, active, ks = local
            total += subset_block(data, moment, start_orders, members, others, active, ks)
        out[s] = total / len(members_list)
    return out


def bootstrap_task(raw, subsets, blocked, variant, draw):
    n = len(raw)
    uniforms = generator(SEED, 2, variant, draw).random(n // BLOCK + 1)
    return panel_means(raw, subsets, K.block_weights(n, BLOCK, uniforms), blocked)


def deltas(means):
    return np.stack([means[..., 0, :] - means[..., 1, :], means[..., 2, :] - means[..., 3, :]], axis=-2)


def run_variant(name, code, raw, sectors, subsets, draws, blocked=None):
    n = len(raw)
    point = panel_means(raw, subsets, np.ones(n, dtype=np.int64), blocked)
    boot = np.array(run_parallel(bootstrap_task, [(raw, subsets, blocked, code, b) for b in range(draws)]))
    estimate, samples = deltas(point), deltas(boot)
    low, high = percentile_interval(samples)
    rows = []
    for s, size in enumerate(subsets):
        for d, pair in enumerate(("pca", "loo")):
            for e, exponent in enumerate(EXPONENTS):
                value = estimate[s, d, e]
                rows.append(dict(
                    variant=name, p=size, pair=pair, exponent=exponent, delta=value,
                    low=low[s, d, e], high=high[s, d, e], basic_low=2 * value - high[s, d, e],
                    basic_high=2 * value - low[s, d, e], boot_mean=samples[:, s, d, e].mean(),
                    boot_se=samples[:, s, d, e].std(ddof=1), internal=point[s, 2 * d, e],
                    external=point[s, 2 * d + 1, e], draws=draws))
    return pd.DataFrame(rows), samples


def calibrate(raw):
    n, p = raw.shape
    ones = np.ones(n, dtype=np.int64)
    data = K.standardize(raw, ones)
    moment = K.second_moment(data, ones)
    residuals, scores = [], []
    for i in range(p):
        score, _ = external_score(data, moment, np.setdiff1d(np.arange(p), [i]))
        residuals.append(K.remove_score(data[:, i:i + 1], score, ones)[:, 0])
        scores.append(score)
    residuals = np.array(residuals).T
    scales = residuals.std(axis=0)
    unit = residuals / scales
    pooled = np.sort(unit.ravel())
    df, _, scale = stats.t.fit(pooled, floc=0)
    score = scores[0] / scores[0].std()
    factor_df, _, factor_scale = stats.t.fit(score, floc=0)
    level = 1 - tail_count(n) / n
    quantile = (np.quantile(pooled, level) - np.quantile(pooled, 1 - level)) / 2
    asset_quantiles = (np.quantile(unit, level, axis=0) - np.quantile(unit, 1 - level, axis=0)) / 2
    return dict(df=df, scale=scale, factor_df=factor_df, factor_scale=factor_scale, level=level,
                quantile=quantile / scale, fitted_quantile=stats.t.ppf(level, df),
                quantile_low=np.quantile(asset_quantiles, 0.1) / scale,
                quantile_high=np.quantile(asset_quantiles, 0.9) / scale,
                scales=scales, loadings=np.sqrt(np.clip(1 - scales ** 2, 0, None)), unit=unit)


def predict(raw, subsets, calibration):
    curve = LimitCurve(calibration["df"])
    n, p = raw.shape
    ones = np.ones(n, dtype=np.int64)
    data = K.standardize(raw, ones)
    moment = K.second_moment(data, ones)
    rows = []
    for size, members_list in subsets.items():
        records = []
        for members in members_list:
            others = np.setdiff1d(np.arange(p), members)
            internal, external, loo, average, inner, score, vector = subset_residuals(data, moment, members, others, ones)
            scale = external.std(axis=0)
            geometry = np.outer(scale * vector, vector / scale) / (vector @ vector)
            mask = ~np.eye(size, dtype=bool)
            total = inner.sum(axis=1)
            slopes = np.array([np.polyfit((total - inner[:, j]) / (size - 1), inner[:, j], 1)[0] for j in range(size)])
            loo_scale = average.std(axis=0)
            loo_geometry = np.outer(loo_scale, slopes / loo_scale) / (size - 1)
            record = {"geometry": geometry[mask].mean(), "loo_geometry": loo_geometry[mask].mean()}
            record["g_loo_quantile"] = curve(calibration["quantile"] * loo_geometry[mask]).mean() - 0.5
            for label in ("quantile", "quantile_low", "quantile_high"):
                record["lambda_" + label] = calibration[label] * geometry[mask].mean()
                record["g_" + label] = curve(calibration[label] * geometry[mask]).mean() - 0.5
            for label, residual in zip(METHODS, (internal, external, loo, average)):
                record["r2_" + label] = 1 - residual.var(axis=0).mean()
                joined = np.column_stack([score, residual])
                psi = K.psi_matrix(joined, tail_count(n))
                record["market_psi_" + label] = (psi[0, 1:].mean() + psi[1:, 0].mean()) / 2
            records.append(record)
        rows.append({"p": size, **pd.DataFrame(records).mean().to_dict()})
    return pd.DataFrame(rows)


def simulate_task(kind, calibration, subsets, n, draw):
    rng = generator(SEED, 3 if kind == "student" else 4, draw)
    scales, loadings = calibration["scales"], calibration["loadings"]
    p = len(scales)
    factor = rng.standard_t(calibration["factor_df"], n) * calibration["factor_scale"]
    if kind == "student":
        shocks = rng.standard_t(calibration["df"], (n, p)) * calibration["scale"]
    else:
        shocks = rng.permuted(calibration["unit"], axis=0)
    return panel_means(factor[:, None] * loadings + shocks * scales, subsets, np.ones(n, dtype=np.int64))


def simulate(calibration, subsets, n, panels, per_size=100):
    reduced = {size: members[:per_size] for size, members in subsets.items()}
    rows = []
    for kind in ("student", "permuted"):
        values = deltas(np.array(run_parallel(simulate_task, [(kind, calibration, reduced, n, d) for d in range(panels)])))
        for s, size in enumerate(reduced):
            for d, pair in enumerate(("pca", "loo")):
                sample = values[:, s, d, MAIN]
                rows.append(dict(kind=kind, p=size, pair=pair, delta=sample.mean(),
                                 se=sample.std(ddof=1) / np.sqrt(panels), panel_sd=sample.std(ddof=1),
                                 low=np.quantile(sample, 0.025), high=np.quantile(sample, 0.975)))
    return pd.DataFrame(rows)


def evaluate(table, simulation):
    main = table[(table.variant == "main") & (table.exponent == 0.35)]
    verdict = {}
    for pair in ("pca", "loo"):
        rows = main[main["pair"] == pair].set_index("p")
        curve = simulation[(simulation["pair"] == pair) & (simulation.kind == "student")].set_index("p").delta
        inside = (curve >= rows.low) & (curve <= rows.high)
        inside_basic = (curve >= rows.basic_low) & (curve <= rows.basic_high)
        verdict[pair] = dict(
            positive_small_p=bool((rows.loc[[3, 5, 10], "low"] > 0).all()),
            positive_small_p_basic=bool((rows.loc[[3, 5, 10], "basic_low"] > 0).all()),
            decreasing=bool((np.diff(rows.delta) < 0).all()), simulation_inside=int(inside.sum()),
            simulation_inside_basic=int(inside_basic.sum()), quantitative_match=bool(inside.sum() >= 4))
    return verdict


def main(draws=999, sensitivity_draws=299, panels=200, count=N_SUBSETS):
    panels_data = load_panels()
    innovations, returns = panels_data["innovations"], 100 * panels_data["returns"]
    sectors, symbols = panels_data["sectors"], panels_data["symbols"]
    with Timer() as timer:
        subsets = draw_subsets(sectors, count)
        calibration = calibrate(innovations)
        prediction = predict(innovations, subsets, calibration)
        simulation = simulate(calibration, subsets, len(innovations), panels)
        save_table(prediction, "e4_prediction")
        save_table(simulation, "e4_simulation")
        main_table, samples = run_variant("main", 0, innovations, sectors, subsets, draws)
        tables = [main_table]
        save_table(main_table, "e4_delta")
        tables.append(run_variant("returns", 1, returns, sectors, subsets, sensitivity_draws)[0])
        for code, (name, removed) in enumerate(EXCLUDED.items(), start=4):
            keep = ~np.isin(symbols, removed)
            tables.append(run_variant(name, code, innovations[:, keep], sectors[keep],
                                      draw_subsets(sectors[keep], count), sensitivity_draws)[0])
        tables.append(run_variant("drop_limit_days", 3, innovations, sectors,
                                  {s: m[:100] for s, m in subsets.items()}, sensitivity_draws,
                                  panels_data["near_limit"])[0])
        table = pd.concat(tables)
        save_table(table, "e4_delta")
    steps = samples[:, :-1, 0, MAIN] - samples[:, 1:, 0, MAIN]
    extreme = np.zeros_like(panels_data["near_limit"])
    k = tail_count(len(innovations))
    order = np.argsort(innovations, axis=0)
    np.put_along_axis(extreme, np.r_[order[:k], order[-k:]], True, axis=0)
    save_summary("e4_summary", {
        "verdict": evaluate(table, simulation),
        "calibration": {key: calibration[key] for key in
                        ("df", "scale", "factor_df", "level", "quantile", "fitted_quantile", "quantile_low", "quantile_high")},
        "step_decrease_probability": (steps > 0).mean(axis=0).tolist(),
        "extremes_near_limit_share": float(panels_data["near_limit"][extreme].mean()),
        "seconds": timer.seconds})


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        main(4, 2, 4, 10)
    else:
        main()
