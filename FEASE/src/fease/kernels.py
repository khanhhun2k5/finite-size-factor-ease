import numpy as np
from numba import njit


@njit(cache=True)
def refine_order(column, initial):
    order = initial.copy()
    for position in range(1, order.size):
        row = order[position]
        value = column[row]
        slot = position - 1
        while slot >= 0 and column[order[slot]] > value:
            order[slot + 1] = order[slot]
            slot -= 1
        order[slot + 1] = row
    return order


@njit(cache=True)
def column_orders(data):
    n, p = data.shape
    orders = np.empty((p, n), dtype=np.int64)
    for j in range(p):
        orders[j] = np.argsort(data[:, j].copy(), kind="mergesort")
    return orders


@njit(cache=True)
def refined_orders(data, initial):
    n, p = data.shape
    orders = np.empty((p, n), dtype=np.int64)
    for j in range(p):
        orders[j] = refine_order(data[:, j].copy(), initial[j])
    return orders


@njit(cache=True)
def extremeness(data, orders, weights):
    n, p = data.shape
    total = weights.sum()
    scores = np.empty((n, p))
    for j in range(p):
        order = orders[j]
        start = 0
        below = 0
        while start < n:
            stop = start + 1
            group = weights[order[start]]
            while stop < n and data[order[stop], j] == data[order[start], j]:
                group += weights[order[stop]]
                stop += 1
            value = abs((2 * below + group) / total - 1.0)
            for position in range(start, stop):
                scores[order[position], j] = value
            below += group
            start = stop
    return scores


@njit(cache=True)
def psi_from_orders(scores, orders, weights, k):
    n, p = scores.shape
    psi = np.zeros((p, p))
    for i in range(p):
        order = orders[i]
        for side in range(2):
            remaining = k
            position = 0 if side == 0 else n - 1
            step = 1 if side == 0 else -1
            while remaining > 0:
                row = order[position]
                position += step
                count = min(weights[row], remaining)
                if count == 0:
                    continue
                for j in range(p):
                    psi[i, j] += count * scores[row, j]
                remaining -= count
    psi /= 2 * k
    for i in range(p):
        psi[i, i] = np.nan
    return psi


@njit(cache=True)
def weighted_psi(data, weights, k):
    orders = column_orders(data)
    return psi_from_orders(extremeness(data, orders, weights), orders, weights, k)


@njit(cache=True)
def psi_matrix(data, k):
    return weighted_psi(data, np.ones(data.shape[0], dtype=np.int64), k)


@njit(cache=True)
def off_diagonal_mean(matrix):
    p = matrix.shape[0]
    total = 0.0
    for i in range(p):
        for j in range(p):
            if i != j:
                total += matrix[i, j]
    return total / (p * (p - 1))


@njit(cache=True)
def standardize(data, weights):
    n, p = data.shape
    total = weights.sum()
    out = np.empty((n, p))
    for j in range(p):
        mean = 0.0
        for t in range(n):
            mean += weights[t] * data[t, j]
        mean /= total
        variance = 0.0
        for t in range(n):
            variance += weights[t] * (data[t, j] - mean) ** 2
        scale = np.sqrt(variance / total)
        for t in range(n):
            out[t, j] = (data[t, j] - mean) / scale
    return out


@njit(cache=True)
def second_moment(data, weights):
    n, p = data.shape
    scaled = np.empty((n, p))
    for t in range(n):
        for j in range(p):
            scaled[t, j] = data[t, j] * weights[t]
    return data.T @ scaled / weights.sum()


@njit(cache=True)
def leading_eigenvector(matrix):
    p = matrix.shape[0]
    vector = np.ones(p) / np.sqrt(p)
    for _ in range(5000):
        image = matrix @ vector
        image /= np.sqrt((image * image).sum())
        change = np.abs(image - vector).max()
        vector = image
        if change < 1e-10:
            break
    return vector


@njit(cache=True)
def remove_score(data, score, weights):
    n, p = data.shape
    total = weights.sum()
    mean_score = 0.0
    for t in range(n):
        mean_score += weights[t] * score[t]
    mean_score /= total
    denominator = 0.0
    for t in range(n):
        denominator += weights[t] * (score[t] - mean_score) ** 2
    residual = np.empty((n, p))
    for j in range(p):
        numerator, mean_column = 0.0, 0.0
        for t in range(n):
            numerator += weights[t] * (score[t] - mean_score) * data[t, j]
            mean_column += weights[t] * data[t, j]
        slope = numerator / denominator
        mean_column /= total
        for t in range(n):
            residual[t, j] = data[t, j] - mean_column - slope * (score[t] - mean_score)
    return residual


@njit(cache=True)
def project_out(data, vector):
    n, p = data.shape
    score = data @ vector
    norm = (vector * vector).sum()
    residual = np.empty((n, p))
    for t in range(n):
        for j in range(p):
            residual[t, j] = data[t, j] - score[t] * vector[j] / norm
    return residual


@njit(cache=True)
def pca_residual(centered, weights):
    vector = leading_eigenvector(second_moment(centered, weights))
    return project_out(centered, vector), vector


@njit(cache=True)
def loo_residual(data, weights):
    n, p = data.shape
    total = np.zeros(n)
    for t in range(n):
        for j in range(p):
            total[t] += data[t, j]
    residual = np.empty((n, p))
    for j in range(p):
        proxy = np.empty(n)
        for t in range(n):
            proxy[t] = (total[t] - data[t, j]) / (p - 1)
        residual[:, j] = remove_score(data[:, j:j + 1], proxy, weights)[:, 0]
    return residual


@njit(cache=True)
def ease_order(psi, jitter):
    p = psi.shape[0]
    scores = psi + 1e-9 * jitter
    active = np.ones(p, dtype=np.bool_)
    order = np.empty(p, dtype=np.int64)
    for step in range(p):
        best, best_score = -1, np.inf
        for j in range(p):
            if not active[j]:
                continue
            worst = -np.inf
            for i in range(p):
                if active[i] and i != j and scores[i, j] > worst:
                    worst = scores[i, j]
            if best < 0 or worst < best_score:
                best, best_score = j, worst
        order[step] = best
        active[best] = False
    return order


@njit(cache=True)
def block_weights(n, block, uniforms):
    weights = np.zeros(n, dtype=np.int64)
    filled = 0
    draw = 0
    while filled < n:
        start = int(uniforms[draw] * n)
        draw += 1
        for offset in range(min(block, n - filled)):
            weights[(start + offset) % n] += 1
            filled += 1
    return weights


@njit(cache=True)
def weighted_correlation(first, second, weights):
    total = weights.sum()
    mean_first = (weights * first).sum() / total
    mean_second = (weights * second).sum() / total
    cross, square_first, square_second = 0.0, 0.0, 0.0
    for t in range(first.size):
        a, b = first[t] - mean_first, second[t] - mean_second
        cross += weights[t] * a * b
        square_first += weights[t] * a * a
        square_second += weights[t] * b * b
    return cross / np.sqrt(square_first * square_second)


@njit(cache=True)
def signed_ranks(data, orders, weights):
    n, p = data.shape
    total = weights.sum()
    ranks = np.empty((n, p))
    for j in range(p):
        order = orders[j]
        start = 0
        below = 0
        while start < n:
            stop = start + 1
            group = weights[order[start]]
            while stop < n and data[order[stop], j] == data[order[start], j]:
                group += weights[order[stop]]
                stop += 1
            for position in range(start, stop):
                ranks[order[position], j] = (2 * below + group) / total - 1.0
            below += group
            start = stop
    return ranks


@njit(cache=True)
def dependence_matrices(data, weights, k):
    p = data.shape[1]
    orders = column_orders(data)
    ranks = signed_ranks(data, orders, weights)
    psi = psi_from_orders(np.abs(ranks), orders, weights, k)
    pearson, spearman = np.full((p, p), np.nan), np.full((p, p), np.nan)
    for i in range(p):
        for j in range(i + 1, p):
            pearson[i, j] = pearson[j, i] = weighted_correlation(data[:, i], data[:, j], weights)
            spearman[i, j] = spearman[j, i] = weighted_correlation(ranks[:, i], ranks[:, j], weights)
    return psi, pearson, spearman


@njit(cache=True)
def dispersion_adjusted_matrices(residual, weights, k):
    n, p = residual.shape
    orders = column_orders(residual)
    absolute = np.zeros(n)
    for t in range(n):
        for j in range(p):
            absolute[t] += abs(residual[t, j])
    psi = np.full((p, p), np.nan)
    pearson, spearman = np.full((p, p), np.nan), np.full((p, p), np.nan)
    pair = np.empty((n, 2))
    for i in range(p):
        for j in range(i + 1, p):
            for t in range(n):
                scale = (absolute[t] - abs(residual[t, i]) - abs(residual[t, j])) / (p - 2)
                pair[t, 0] = residual[t, i] / scale
                pair[t, 1] = residual[t, j] / scale
            pair_orders = np.empty((2, n), dtype=np.int64)
            pair_orders[0] = refine_order(pair[:, 0].copy(), orders[i])
            pair_orders[1] = refine_order(pair[:, 1].copy(), orders[j])
            ranks = signed_ranks(pair, pair_orders, weights)
            local = psi_from_orders(np.abs(ranks), pair_orders, weights, k)
            psi[i, j], psi[j, i] = local[0, 1], local[1, 0]
            pearson[i, j] = pearson[j, i] = weighted_correlation(pair[:, 0], pair[:, 1], weights)
            spearman[i, j] = spearman[j, i] = weighted_correlation(ranks[:, 0], ranks[:, 1], weights)
    return psi, pearson, spearman


@njit(cache=True)
def asymmetry_vector(psi):
    p = psi.shape[0]
    out = np.empty(p * (p - 1) // 2)
    position = 0
    for i in range(p):
        for j in range(i + 1, p):
            out[position] = psi[i, j] - psi[j, i]
            position += 1
    return out


@njit(cache=True)
def bootstrap_asymmetry(data, refit_loo, k, block, uniforms):
    n, p = data.shape
    ones = np.ones(n, dtype=np.int64)
    base = loo_residual(data, ones) if refit_loo else data
    base_orders = column_orders(base)
    estimate = asymmetry_vector(psi_from_orders(extremeness(base, base_orders, ones), base_orders, ones, k))
    draws = np.empty((uniforms.shape[0], estimate.size), dtype=np.float32)
    for b in range(uniforms.shape[0]):
        weights = block_weights(n, block, uniforms[b])
        if refit_loo:
            residual = loo_residual(data, weights)
            orders = refined_orders(residual, base_orders)
        else:
            residual, orders = data, base_orders
        psi = psi_from_orders(extremeness(residual, orders, weights), orders, weights, k)
        draws[b] = asymmetry_vector(psi)
    return estimate, draws
