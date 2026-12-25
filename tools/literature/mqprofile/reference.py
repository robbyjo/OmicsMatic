# SPDX-License-Identifier: GPL-3.0-or-later
"""Brute-force, standard-library reference for small retention-time alignment controls.

This independently evaluates the project's alignment rules on measured feature
tables. It is not a reference run of the licensed MaxQuant software.
"""

from bisect import bisect_right
from itertools import combinations
from math import ceil, exp, fsum


def _landmarks(rows, left, right, ppm, window):
    """Mutual unique minima, without an index or an input-order tie breaker."""
    def best(i, candidates):
        a = rows[i]
        scores = []
        for j in candidates:
            b = rows[j]
            if a["charge"] != b["charge"]:
                continue
            dt = abs(a["time"] - b["time"])
            error = abs(a["mass"] - b["mass"]) / min(a["mass"], b["mass"]) * 1e6
            if dt <= window and error <= ppm:
                scores.append(((error, dt), j))
        if scores:
            scores.sort()
            if len(scores) == 1 or scores[0][0] != scores[1][0]:
                return scores[0][1]
        return None

    reverse = {j: best(j, left) for j in right}
    pairs = []
    for i in left:
        j = best(i, right)
        if j is not None and reverse[j] == i:
            pairs.append((i, j))
    return pairs


def _mode(points, q, window):
    """Evaluate the product kernel on a grid, then refine its first maximum."""
    distances = sorted(abs(x - q) for x, d in points)
    hx = max((points[-1][0] - points[0][0]) / 40,
             distances[min(7, len(points)) - 1] / 2)
    shifts = [d for x, d in points]
    low, high = min(shifts), max(shifts)
    hd = max(window / 32, (high - low) / 192)

    def kernel(delta, bandwidth):
        if bandwidth == 0:
            return 1.0
        if abs(delta) > 4 * bandwidth:
            return 0.0
        return exp(-0.5 * (delta / bandwidth) ** 2)

    horizontal = [(d, kernel(x - q, hx)) for x, d in points]

    def weights(center):
        return [(d, w * kernel(d - center, hd)) for d, w in horizontal]

    def density(center):
        return fsum(w for d, w in weights(center))

    grid = [low + k * hd for k in range(ceil((high - low) / hd) + 1)]
    center = max(grid, key=density)
    for _ in range(24):
        weighted = weights(center)
        updated = fsum(d * w for d, w in weighted) / fsum(w for d, w in weighted)
        if abs(updated - center) <= 1e-9 * hd:
            return updated
        center = updated
    return center


def _isotonic(values):
    """Least-squares monotone projection with unit weights on distinct knots."""
    blocks = []
    for item in values:
        blocks.append([item])
        while len(blocks) >= 2:
            a, b = blocks[-2:]
            if fsum(a) / len(a) <= fsum(b) / len(b):
                break
            blocks[-2:] = [a + b]
    return [fsum(block) / len(block) for block in blocks for _ in block]


def _mapping(points, window):
    points = sorted(points)
    n = len(points)
    count = min(65, n)
    knots = sorted({points[i * (n - 1) // max(1, count - 1)][0] for i in range(count)})
    projected = _isotonic(0.99 * q + _mode(points, q, window) for q in knots)
    corrected = [y + 0.01 * q for q, y in zip(knots, projected)]

    def transform(t):
        if t <= knots[0]:
            return t + (corrected[0] - knots[0])
        if t >= knots[-1]:
            return t + (corrected[-1] - knots[-1])
        right = bisect_right(knots, t)
        left = right - 1
        fraction = (t - knots[left]) / (knots[right] - knots[left])
        return corrected[left] + fraction * (corrected[right] - corrected[left])

    return transform


def align(rows, ppm, window, minimum):
    """Return aligned times and one-based component labels in original row order."""
    if minimum < 1 or window <= 0 or ppm < 0:
        raise ValueError("Expected a positive window and minimum, and nonnegative ppm")
    by_run = {}
    design = {}
    for i, row in enumerate(rows):
        run = row["run"]
        key = row["set"], row["fraction"]
        if design.setdefault(run, key) != key:
            raise ValueError("Run has conflicting set or fraction assignments")
        by_run.setdefault(run, []).append(i)

    # Freeze all pairwise correspondences before applying any transformations.
    edges = []
    for a, b in combinations(sorted(by_run), 2):
        if design[a][0] != design[b][0] or abs(design[a][1] - design[b][1]) > 1:
            continue
        pairs = _landmarks(rows, by_run[a], by_run[b], ppm, window)
        n = len(pairs)
        if n >= minimum:
            dice = 2 * n / (len(by_run[a]) + len(by_run[b]))
            edges.append((-dice, -n, a, b, pairs))

    aligned = [float(row["time"]) for row in rows]
    forest = [{run} for run in sorted(by_run)]
    for _, _, a, b, pairs in sorted(edges):
        fixed = next(group for group in forest if a in group)
        moving = next(group for group in forest if b in group)
        if fixed is moving:
            continue
        if (-len(fixed), min(fixed)) > (-len(moving), min(moving)):
            fixed, moving = moving, fixed
            pairs = [(j, i) for i, j in pairs]
        points = [(aligned[j], aligned[i] - aligned[j]) for i, j in pairs]
        transform = _mapping(points, window)
        for run in moving:
            for i in by_run[run]:
                aligned[i] = transform(aligned[i])
        forest.remove(moving)
        fixed.update(moving)

    labels = {run: number for number, group in enumerate(sorted(forest, key=min), 1)
              for run in group}
    return aligned, [labels[row["run"]] for row in rows]
