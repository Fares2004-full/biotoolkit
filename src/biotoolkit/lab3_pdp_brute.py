"""Lab 3: brute-force partial digest problem."""

from collections import Counter
from itertools import combinations


def delta_multiset(X: list[int]) -> Counter:
    """Return the pairwise distance multiset of coordinates in X as a Counter."""
    return Counter(abs(a - b) for a, b in combinations(X, 2))


def n_from_len(m: int) -> int | None:
    """Return n such that n * (n - 1) // 2 == m, or None if no integer n exists."""
    if m < 0:
        return None
    n = round((1 + (1 + 8 * m) ** 0.5) / 2)
    return n if n * (n - 1) // 2 == m else None


def brute_force_pdp(L: list[int]) -> list[list[int]]:
    """Find all 0-based site sets X whose pairwise distance multiset equals L.

    Returns a canonically sorted list of solutions.
    Edge cases:
    - Empty L or invalid multiset length m != n*(n-1)/2: returns [].
    """
    if not L:
        return []
    L_sorted = sorted(L)
    w = max(L_sorted)
    target = Counter(L_sorted)
    n = n_from_len(len(L_sorted))
    if n is None or n < 2:
        return []
    cand = sorted(v for v in set(L_sorted) if 0 < v < w)
    sols = [
        sorted((0, w) + inner)
        for inner in combinations(cand, n - 2)
        if delta_multiset(sorted((0, w) + inner)) == target
    ]
    return sorted(sols)


def mirror(X: list[int]) -> list[int]:
    """Return the reflection of 0-based site positions X across max(X). Returns [] for empty X."""
    if not X:
        return []
    w = max(X)
    return sorted(w - x for x in X)