"""Lab 5: motifs, profiles, consensus, greedy search, and brute-force motif search."""

from itertools import product
from math import log2

ALPHABET = "ACGT"


def profile(sub: list[str]) -> dict[str, list[int]]:
    """Return base-count profile dict for aligned uppercase motif substrings.

    Returns empty count lists for empty input.
    """
    if not sub or not sub[0]:
        return {b: [] for b in ALPHABET}
    sub_u = [s.upper() for s in sub]
    l = len(sub_u[0])
    return {b: [sum(s[i] == b for s in sub_u) for i in range(l)] for b in ALPHABET}


def consensus(sub: list[str]) -> str:
    """Return the consensus string of aligned motif substrings.

    Ties are broken deterministically in A, C, G, T order. Returns "" for empty input.
    """
    if not sub or not sub[0]:
        return ""
    p = profile(sub)
    l = len(sub[0])
    return "".join(max(ALPHABET, key=lambda b: p[b][i]) for i in range(l))


def score(sub: list[str]) -> int:
    """Return the consensus match score of aligned motif substrings. Returns 0 for empty input."""
    if not sub or not sub[0]:
        return 0
    p = profile(sub)
    return sum(max(p[b][i] for b in ALPHABET) for i in range(len(sub[0])))


def info_content(counts: list[int]) -> float:
    """Return column information content in bits (2 - entropy). Returns 0.0 if sum(counts) <= 0."""
    t = sum(counts)
    if t <= 0:
        return 0.0
    return 2.0 + sum((c / t) * log2(c / t) for c in counts if c > 0)


def consensus_score(dna: list[str], s: list[int] | tuple[int, ...], l: int) -> int:
    """Return the motif score for 1-based start positions `s` of length `l` across `dna`.

    Returns 0 if inputs are empty, l <= 0, or any window is out of bounds.
    """
    if not dna or not s or l <= 0 or len(dna) != len(s):
        return 0
    sub: list[str] = []
    for seq, p in zip(dna, s):
        if p < 1 or p - 1 + l > len(seq):
            return 0
        sub.append(seq[p - 1:p - 1 + l].upper())
    return score(sub)


def windows(s: str, l: int) -> list[str]:
    """Return all length-l substrings of s (uppercase). Returns [] if l <= 0 or l > len(s)."""
    if l <= 0 or l > len(s):
        return []
    u = s.upper()
    return [u[i:i + l] for i in range(len(u) - l + 1)]


def greedy_motif_search(dna: list[str], l: int) -> list[str]:
    """Greedy motif search over uppercase sequences; returns one chosen l-mer per sequence.

    Edge cases:
    - Empty dna, l <= 0, or l > shortest sequence length: returns [].
    - Single sequence: returns [first l-mer].
    """
    if not dna or l <= 0 or any(len(s) < l for s in dna):
        return []
    dna_u = [s.upper() for s in dna]
    if len(dna_u) == 1:
        return [windows(dna_u[0], l)[0]]
    bp = max(
        ((a, b) for a in windows(dna_u[0], l) for b in windows(dna_u[1], l)),
        key=lambda ab: score(list(ab)),
    )
    ch = list(bp)
    for s in dna_u[2:]:
        ch.append(max(windows(s, l), key=lambda w: score(ch + [w])))
    return ch


def brute_force_motif(dna: list[str], l: int) -> tuple[tuple[int, ...] | None, int]:
    """Exhaustive motif search returning (1-based start tuple, best score).

    Edge cases:
    - Empty dna, l <= 0, or l > shortest sequence length: returns (None, 0).
    """
    if not dna or l <= 0 or any(len(s) < l for s in dna):
        return None, 0
    dna_u = [s.upper() for s in dna]
    best: tuple[int, ...] | None = None
    bs = -1
    for sv in product(*[range(1, len(s) - l + 2) for s in dna_u]):
        sc = consensus_score(dna_u, sv, l)
        if sc > bs:
            best, bs = sv, sc
    return best, bs