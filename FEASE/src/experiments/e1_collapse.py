import sys

import numpy as np
import pandas as pd
from scipy.stats import t

from fease.common import Timer, generator, run_parallel, save_summary, save_table
from fease.limit import LimitCurve

SEED = 20261201
DFS = (2.5, 3, 4, 5)
SIZES = (5, 10, 20, 40, 80, 160)
RATIOS = (0.1, 0.25, 0.5, 1, 2, 4, 8)
METHODS = ("pca", "loo")
TARGET_SE = 0.003
BLOCKS = 10
CHUNK = 20000


def source_weights(method, p):
    first = np.full(p + 1, -1 / p)
    second = first.copy()
    if method == "pca":
        first[0], second[1] = 1 - 1 / p, 1 - 1 / p
        first[p], second[p] = 0.0, 0.0
    else:
        first[0], second[1] = 1.0, 1.0
        first[p], second[p] = 1 / p, 1 / p
    return first, second


def proposal_sample(rng, first, second, threshold, df, size):
    p = len(first) - 1
    active = np.flatnonzero(first)
    others = len(active) - 1
    cuts = np.full(p + 1, np.inf)
    cuts[active] = threshold / (2 * others)
    cuts[0] = threshold / 2
    bounds = cuts[active] / np.abs(first[active])
    tails = t.sf(bounds, df)
    mixture = np.full(len(active), 0.15 / others)
    mixture[0] = 0.85
    draws = rng.standard_t(df, (size, p + 1))
    component = rng.choice(len(active), size, p=mixture)
    source = active[component]
    draws[np.arange(size), source] = np.sign(first[source]) * t.isf(rng.random(size) * tails[component], df)
    density = ((draws[:, active] * first[active] > cuts[active]) * (mixture / tails)).sum(axis=1)
    return draws @ first, draws @ second, 1 / density


def locate_threshold(rng, first, second, tail, df, size):
    start = 0.5 * t.isf(tail, df)
    for _ in range(30):
        value, _, weight = proposal_sample(rng, first, second, start, df, size)
        inside = value > start
        order = np.argsort(-value[inside])
        mass = np.cumsum(weight[inside][order]) / size
        if mass[-1] > tail:
            position = np.searchsorted(mass, tail)
            return value[inside][order][position]
        start *= 0.7
    raise RuntimeError("Threshold search failed")


def conditional_response(df, p, ratio, method, seed_block, size):
    rng = generator(SEED, DFS.index(df), p, RATIOS.index(ratio), METHODS.index(method), seed_block)
    first, second = source_weights(method, p)
    tail = t.sf(ratio * p, df)
    threshold = locate_threshold(rng, first, second, tail, df, CHUNK)
    reference = np.sort(np.concatenate([rng.standard_t(df, (CHUNK, p + 1)) @ second for _ in range(5)]))
    numerator, denominator, squares = 0.0, 0.0, 0.0
    for _ in range(size // CHUNK):
        value, target, weight = proposal_sample(rng, first, second, threshold, df, CHUNK)
        weight = weight * (value > threshold)
        response = np.abs(2 * np.searchsorted(reference, target, side="right") / len(reference) - 1)
        numerator += (weight * response).sum()
        denominator += weight.sum()
        squares += (weight ** 2).sum()
    return numerator / denominator, denominator / size / tail, denominator ** 2 / squares


def estimate_point(df, p, ratio, method):
    size = CHUNK
    batches = []
    block = 0
    while True:
        for _ in range(BLOCKS):
            batches.append((size, *conditional_response(df, p, ratio, method, block, size)))
            block += 1
        sizes, values, coverage, effective = map(np.array, zip(*batches))
        share = sizes / sizes.sum()
        mean = share @ values
        error = np.sqrt((share ** 2 @ (values - mean) ** 2) * len(values) / (len(values) - 1))
        if error <= TARGET_SE or block >= 4 * BLOCKS:
            return dict(df=df, p=p, ratio=ratio, method=method, level=t.cdf(ratio * p, df), psi=mean, se=error,
                        blocks=block, tail_ratio=share @ coverage, min_effective=effective.min())


def main(dfs=DFS, sizes=SIZES):
    with Timer() as timer:
        tasks = [(df, p, ratio, method) for p in sorted(sizes, reverse=True) for df in dfs for ratio in RATIOS
                 for method in METHODS]
        table = pd.DataFrame(run_parallel(estimate_point, tasks))
        curves = {df: LimitCurve(df) for df in dfs}
        table["limit"] = [curves[df].exact(ratio) for df, ratio in zip(table.df, table.ratio)]
        table["gap"] = table.psi - table.limit
        table["abs_gap"] = table.gap.abs()
        save_table(table.sort_values(["method", "df", "p", "ratio"]), "e1_collapse")
    grouped = table.groupby(["method", "df", "p"])
    summary = grouped["abs_gap"].agg(max_gap="max", mean_gap="mean").reset_index()
    summary["se_at_max"] = [group.loc[group.abs_gap.idxmax(), "se"] for _, group in grouped]
    save_table(summary, "e1_summary")
    large = summary[summary.p >= 80]
    monotone = {}
    for (method, df), rows in summary.sort_values("p").groupby(["method", "df"]):
        slack = 2 * np.hypot(rows.se_at_max.to_numpy()[1:], rows.se_at_max.to_numpy()[:-1])
        monotone[f"{method}_{df}"] = bool((np.diff(rows.max_gap) <= slack).all())
    save_summary("e1_summary", {
        "max_gap_large_p": float(large.max_gap.max()) if len(large) else None,
        "pass_gap": bool((large.max_gap <= 0.02).all()), "decreasing_within_error": monotone,
        "max_se": float(table.se.max()), "min_effective": float(table.min_effective.min()),
        "tail_ratio_range": [float(table.tail_ratio.min()), float(table.tail_ratio.max())],
        "seconds": timer.seconds})


if __name__ == "__main__":
    if "--smoke" in sys.argv:
        main((3,), (5, 20))
    else:
        main()
