"""Bounded, monotonic CDS matching with unit penalties for skipped blocks."""
import numpy as np


def phase_matrix(x, y, window=5):
    cost = np.full((len(x), len(y)), np.inf)
    for i, phase in enumerate(x):
        for j in range(max(0, i-window), min(len(y), i+window+1)):
            if phase is not None and y[j] is not None:
                cost[i, j] = abs(phase - y[j])
    return cost


def len_matrix(x, y, window=5, max_cost=1.5, max_skip=1, legacy=False):
    cost = np.full((len(x), len(y)), np.inf)
    for i, length in enumerate(x):
        # Old code accidentally shrank the band for short second sequences.
        radius = min(window+2, len(y)) if legacy and i and not np.isfinite(cost[i-1]).any() else window
        for j in range(max(0, i-radius), min(len(y), i+radius+1)):
            if length is None or y[j] is None:
                continue
            mean = (length + y[j]) / 2
            diff = abs(length - y[j])
            value = diff / mean if mean else diff
            if value <= max_cost:
                cost[i, j] = value
    return cost


def _best_path(matrix, window):
    n, m = matrix.shape
    previous = list(range(m+1))
    trace = []
    for i, costs in enumerate(matrix, 1):
        row = [i]
        steps = bytearray(m)
        for j, cost in enumerate(costs, 1):
            diagonal = previous[j-1] + cost if abs(i-j) <= window else np.inf
            up, left = previous[j] + 1, row[-1] + 1
            if diagonal <= up and diagonal <= left:
                row.append(diagonal)
            elif up <= left:
                row.append(up)
                steps[j-1] = 1
            else:
                row.append(left)
                steps[j-1] = 2
        previous = row
        trace.append(steps)
    i, j = n, m
    matches = []
    while i and j:
        step = trace[i-1][j-1]
        if not step:
            matches.append((i-1, j-1))
        i -= step != 2
        j -= step != 1
    return matches[::-1]


def find_unique_top_matches(cost_matrix, window=5, top_k=3):
    """Return distinct alignments ordered by full cost including skips.

    A path is a linked list of matches. Different orders of skipping unmatched
    blocks reach the very same node, so they consume only one top-k slot.
    """
    n, m = cost_matrix.shape
    if top_k < 1 or not n or not m:
        return []
    if top_k == 1:
        return [_best_path(cost_matrix, window)]
    paths = [None]
    previous = [[(j, 0)] for j in range(m + 1)]
    for i in range(1, n + 1):
        row = [[(i, 0)]]
        for j in range(1, m + 1):
            options = []
            cost = cost_matrix[i-1, j-1]
            if abs(i-j) <= window and cost < np.inf:
                for value, parent in previous[j-1]:
                    paths.append((i-1, j-1, parent))
                    options.append((value + cost, len(paths)-1))
            options.extend((value+1, node) for value, node in previous[j])
            options.extend((value+1, node) for value, node in row[-1])
            # Stable ties prefer a match, then skipping A, then skipping B.
            best, seen = [], set()
            for value, node in sorted(options, key=lambda item: item[0]):
                if node not in seen:
                    seen.add(node)
                    best.append((value, node))
                    if len(best) == top_k:
                        break
            row.append(best)
        previous = row
    result = []
    for _, node in previous[m]:
        matches = []
        while node:
            i, j, node = paths[node]
            matches.append((i, j))
        result.append(matches[::-1])
    return result
