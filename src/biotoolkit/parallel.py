"""split the brute-force search into pieces, give pieces to K processes.

All three functions return exactly what the serial versions return.
Indexing: motif start positions are 1-based; PDP coordinates are 0-based; permutations use 1..n.
"""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product

from biotoolkit.lab3_pdp_brute import brute_force_pdp, delta_multiset, n_from_len
from biotoolkit.lab5_motif_score import consensus_score
from biotoolkit.lab7_rearrangements import reverse


# ---------------------------------------------------------------- motif ---
def _motif_piece(args):
    dna, l, first = args
    best, best_score = None, -1
    for rest in product(*[range(1, len(s) - l + 2) for s in dna[1:]]):
        starts = (first,) + rest
        score = consensus_score(dna, starts, l)
        if score > best_score:
            best, best_score = starts, score
    return best, best_score


def brute_force_motif_parallel(dna, l, jobs):
    if not dna or l <= 0 or any(len(s) < l for s in dna):
        return None, 0
    dna = [s.upper() for s in dna]
    pieces = [(dna, l, first) for first in range(1, len(dna[0]) - l + 2)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        results = list(pool.map(_motif_piece, pieces))   # results come back in piece order
    best, best_score = None, -1
    for starts, score in results:                        
        if score > best_score:
            best, best_score = starts, score
    return best, best_score


# ------------------------------------------------------------------ PDP ---
def _pdp_piece(args):
    """Try every interior-point choice whose smallest point is `first`."""
    first, bigger, w, target, k = args
    found = []
    for tail in combinations(bigger, k):
        points = sorted((0, w, first) + tail)
        if delta_multiset(points) == target:
            found.append(points)
    return found


def brute_force_pdp_parallel(L, jobs):
    n = n_from_len(len(L)) if L else None
    if n is None or n < 3:
        return brute_force_pdp(L)                       
    w = max(L)
    target = Counter(L)
    cand = sorted(v for v in set(L) if 0 < v < w)
    pieces = [(c, cand[i + 1:], w, target, n - 3) for i, c in enumerate(cand)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        results = list(pool.map(_pdp_piece, pieces))
    return sorted(sol for part in results for sol in part)


# ------------------------------------------------- reversal distance (BFS) ---
def _expand(args):
    """From each permutation in `chunk`, return every permutation one reversal away."""
    chunk, n = args
    out = set()
    for p in chunk:
        for i in range(1, n):
            for j in range(i + 1, n + 1):
                out.add(reverse(p, i, j))
    return out


def bfs_distances_parallel(n, jobs):
    """Exact reversal distance of every permutation of 1..n (same dict as bfs_distances(n))."""
    start = tuple(range(1, n + 1))
    dist = {start: 0}
    frontier = [start]                  # permutations at the current distance
    level = 0
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        while frontier:
            level += 1
            chunks = [(frontier[i::jobs], n) for i in range(jobs)]   # one share of the frontier per worker
            reached = set()
            for part in pool.map(_expand, chunks):
                reached |= part
            frontier = sorted(p for p in reached if p not in dist)   # new permutations = next level
            for p in frontier:
                dist[p] = level
    return dist


# --------------------------------- benchmark ---
if __name__ == "__main__":
    import random
    import time

    # motif benchmark

    rng = random.Random(42)
    dna = ["".join(rng.choice("ACGT") for _ in range(20)) for _ in range(5)]
    serial = None
    for k in (1, 2, 4, 8):
        start = time.perf_counter()
        result = brute_force_motif_parallel(dna, 6, k)
        seconds = time.perf_counter() - start
        serial = serial or (result, seconds)
        print(f"motif K={k}  {seconds:6.2f}s  speedup {serial[1] / seconds:4.2f}x  same result: {result == serial[0]}")

    # bfs benchmark

    serial = None
    for k in (1, 2, 4, 8):
        start = time.perf_counter()
        result = bfs_distances_parallel(8, k)
        seconds = time.perf_counter() - start
        serial = serial or (result, seconds)
        print(f"bfs n=8 K={k}  {seconds:6.2f}s  speedup {serial[1] / seconds:4.2f}x  same result: {result == serial[0]}")


    # pdp benchmark
    rng = random.Random(42)
    X = sorted([0, 60] + rng.sample(range(1, 60), 7))      # a 9-site map
    L = sorted(delta_multiset(X).elements())
    serial = None
    for k in (1, 2, 4, 8):
        start = time.perf_counter()
        result = brute_force_pdp_parallel(L, k)
        seconds = time.perf_counter() - start
        serial = serial or (result, seconds)
        print(f"pdp K={k}  {seconds:6.2f}s  speedup {serial[1] / seconds:4.2f}x  same result: {result == serial[0]}")