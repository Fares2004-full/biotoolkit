"""Lab 4: partial digest (branch and bound) and SPDP."""

from collections import Counter
from itertools import product


def distances(y: int, X: list[int]) -> Counter:
    """Return the multiset of distances from point y to every point in X."""
    return Counter(abs(y - x) for x in X)


def partial_digest(L: list[int]) -> tuple[list[list[int]], dict[str, int]]:
    """Reconstruct all 0-based restriction maps from distance multiset L using branch-and-bound.

    Returns (sorted_solutions, stats) where stats has keys 'calls' and 'tested'.
    Edge case:
    - Empty L: returns ([], {'calls': 0, 'tested': 0}).
    """
    if not L:
        return [], {"calls": 0, "tested": 0}
    rem = Counter(L)
    w = max(rem)
    rem[w] -= 1
    if rem[w] == 0:
        del rem[w]
    sols: list[list[int]] = []
    stats = {"calls": 0, "tested": 0}
    place(rem, [0, w], w, sols, stats)
    sols.sort()
    return sols, stats


def place(L: Counter, X: list[int], w: int, sols: list[list[int]], stats: dict[str, int]) -> None:
    """Recursive branch-and-bound helper for partial_digest."""
    stats["calls"] += 1
    if not L:
        sols.append(sorted(X))
        return
    y = max(L)
    for c in sorted({y, w - y}, reverse=True):
        stats["tested"] += 1
        d = distances(c, X)
        if all(L[k] >= v for k, v in d.items()):
            place(L - d, X + [c], w, sols, stats)


def spdp(gamma: list[int], lam: list[int]) -> tuple[int, list[tuple[int, int]], list[list[int]]]:
    """Solve the simplified partial digest problem from endpoint distances gamma and adjacent lengths lam.

    Returns (w, pairs, sorted_solutions).
    Edge case:
    - Empty gamma or odd length gamma: returns (0, [], []).
    """
    if not gamma or len(gamma) % 2 != 0:
        return 0, [], []
    g = sorted(gamma)
    N = len(g) // 2
    w = g[0] + g[-1]
    pairs = [(g[i], g[-1 - i]) for i in range(N)]
    target = Counter(lam)
    out: list[list[int]] = []
    for ch in product(*pairs):
        pts = sorted((0, w, *ch))
        if Counter(b - a for a, b in zip(pts, pts[1:])) == target:
            out.append(pts)
    out.sort()
    return w, pairs, out