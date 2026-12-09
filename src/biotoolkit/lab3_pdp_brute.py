"""Lab 3: brute-force partial digest problem. Distances are 0-based coordinate differences."""

from collections import Counter
from itertools import combinations


def delta_multiset(X: list) -> Counter:
    return Counter(abs(a - b) for a, b in combinations(X, 2))


def n_from_len(m: int):
    n = round((1 + (1 + 8 * m) ** 0.5) / 2)
    return n if n * (n - 1) // 2 == m else None


def brute_force_pdp(L: list) -> list:
    L = sorted(L)
    w = max(L)
    target = Counter(L)
    n = n_from_len(len(L))
    if n is None:
        return []
    cand = sorted(v for v in set(L) if v < w)
    return [
        sorted((0, w) + inner)
        for inner in combinations(cand, n - 2)
        if delta_multiset(sorted((0, w) + inner)) == target
    ]


def mirror(X: list) -> list:
    w = max(X)
    return sorted(w - x for x in X)
