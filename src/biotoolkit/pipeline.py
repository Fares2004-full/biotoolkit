from __future__ import annotations

import re
from math import comb, prod
from pathlib import Path

from . import (
    lab1_dna as dna,
    lab2_ops as ops,
    lab3_pdp_brute as brute,
    lab4_pdp_bb as bb,
    lab5_motif_score as motif,
    lab6_motif_search as median,
    lab7_rearrangements as rearr,
)

MAX_BF_PDP_CANDIDATES = 2_000_000   # C(|distinct L < w|, n-2)
MAX_BB_PDP_POINTS = 30              # n points in X for PLACE
MAX_BF_MOTIF_VECTORS = 2_000_000    # prod(len(s) - l + 1)
MAX_MEDIAN_LEN = 8                  # median_string_bb pattern length
MAX_BFS_N = 8                       # bfs_distances(n): n! states

DEFAULT_MOTIF_SEQS = [              # Lab 5, Task 3 (used only if the data file is missing)
    "AAAGACAATTACGTACTTACATAACATACACGTC",
    "GCACGAAACTTGTTGGCACGTACGTCCAGTGTGA",
    "TTAACCTACATAGGGTTAAGTAAGTGTGATGCAT",
    "CACGTCCGTTTTACTTGCTGTGTCCACCCCATCG",
    "CTGGCATTTACGTACGTTTATTACACTCAGAAAC",
]
DEFAULT_PERMUTATION = (6, 1, 2, 3, 4, 5)


# ---------------------------------------------------------------- helpers ---
def _read_data(name: str):
    """Return text of data/<name> (cwd first, then repo root) or None."""
    for base in (Path.cwd() / "data", Path(__file__).resolve().parents[2] / "data"):
        p = base / name
        try:
            if p.is_file():
                return p.read_text(encoding="utf-8")
        except OSError:
            pass
    return None


def _gc(seq: str) -> float:
    return dna.gc_content(seq) if seq else 0.0  # empty sequence -> 0.0, no ZeroDivisionError


def _fmt(n: int) -> str:
    return f"{n:,}"


# ----------------------------------------------------------------- stages ---
def _stage1(records: dict, window: int) -> list:
    out = ["[1] FASTA summary", "name length GC"]
    if not records:
        out.append("(no records found)")
    for name, seq in records.items():
        out.append(f"{name} {len(seq)} {_gc(seq):.3f}")
    out.append(f"most GC-rich window (w={window}, start is 1-based):")
    for name, seq in records.items():
        if window < 1 or len(seq) < window:
            out.append(f"{name} skipped (sequence shorter than window)")
        else:
            i0, win, g = dna.most_gc_rich_window(seq, window)  # i0 is 0-based
            out.append(f"{name} start={i0 + 1} {win} {g:.3f}")
    return out


def _stage2(seq, enzyme, sites) -> list:
    out = ["[2] Restriction sites (1-based)", f"enzyme: {enzyme}"]
    if seq is None:
        out.append("skipped: no FASTA records")
    elif not enzyme:
        out.append("skipped: empty enzyme site")
    else:
        out.append(f"positions: {sites}")
    return out


def _stage3(seq, enzyme, cut_offset) -> list:
    out = ["[3] Digest fragments"]
    if seq is None or not enzyme:
        out.append("skipped: no sequence or enzyme")
        return out
    frags = [len(f) for f in ops.digest(seq, enzyme, cut_offset) if f]
    out.append(f"lengths: {frags}")
    return out


def _stage4(seq, X) -> list:
    out = ["[4] Partial digest reconstruction"]
    if seq is None or not seq:
        out.append("skipped: no sequence")
        return out
    out.append(f"sites X (from [2]): {X}")
    if len(X) == 2:
        out.append("skipped: zero cut sites (X = [0, length], nothing to reconstruct)")
        return out
    L = sorted(brute.delta_multiset(X).elements())
    n, w = len(X), max(X)
    out.append(f"L = sorted Delta X: {L}")

    # brute force (improved: interior sites chosen among distinct L-values < w)
    tested = comb(len({v for v in L if v < w}), n - 2)
    out.append("brute_force_pdp")
    if tested > MAX_BF_PDP_CANDIDATES:
        out.append(f"  skipped: {_fmt(tested)} candidates exceeds limit {_fmt(MAX_BF_PDP_CANDIDATES)}")
        bf_sols = None
    else:
        bf_sols = sorted(brute.brute_force_pdp(L))
        out.append(f"  candidates tested: {tested}")
        out.append(f"  solutions: {bf_sols}")

    # branch and bound (PLACE)
    out.append("partial_digest")
    if n > MAX_BB_PDP_POINTS:
        out.append(f"  skipped: {n} points exceeds limit {MAX_BB_PDP_POINTS}")
        pd_sols = None
    else:
        pd_sols, stats = bb.partial_digest(L)
        pd_sols = sorted(pd_sols)
        out.append(f"  recursive calls: {stats['calls']}")
        out.append(f"  candidates tested: {stats['tested']}")
        out.append(f"  solutions: {pd_sols}")

    sols = pd_sols if pd_sols is not None else bf_sols
    if sols is None:
        out.append("reconstructed: not checked (both solvers skipped)")
    elif X in sols:
        out.append("reconstructed: yes (X is among the solutions)")
    elif brute.mirror(X) in sols:
        out.append("reconstructed: yes (mirror image of X is among the solutions)")
    else:
        out.append("reconstructed: NO (X is not among the solutions)")
    return out


def _stage5(records, motif_len) -> list:
    out = ["[5] Motif analysis"]
    if len(records) >= 2:
        seqs = list(records.values())
        out.append(f"source: input FASTA ({len(seqs)} sequences)")
    else:
        text = _read_data("motif_example.txt")
        if text is None:
            seqs, note = list(DEFAULT_MOTIF_SEQS), " (built-in copy)"
        else:
            if ">" in text:
                seqs = list(dna.parse_fasta(text).values())
            else:
                seqs = [ln.strip().upper() for ln in text.splitlines()
                        if ln.strip() and not ln.lstrip().startswith("#")]
            note = ""
        out.append(f"source: data/motif_example.txt{note} ({len(seqs)} sequences)")

    seqs = [s for s in seqs if s]
    l, t = motif_len, len(seqs)
    if t < 2:
        out.append("skipped: need at least 2 non-empty sequences")
        return out
    if l < 1 or l > min(len(s) for s in seqs):
        out.append(f"skipped: motif_len {l} exceeds shortest sequence ({min(len(s) for s in seqs)})")
        return out

    # greedy: returns the chosen l-mers; first occurrence == chosen window (ties keep the first)
    g_mers = motif.greedy_motif_search(seqs, l)
    g_start = tuple(s.find(m) + 1 for s, m in zip(seqs, g_mers))  # 1-based
    g_score = motif.score(g_mers)

    # exact optimum
    n_vec = prod(len(s) - l + 1 for s in seqs)
    if n_vec <= MAX_BF_MOTIF_VECTORS:
        b_start, b_score = motif.brute_force_motif(seqs, l)
    else:
        b_start, b_score = None, None

    # median string (branch and bound)
    if l <= MAX_MEDIAN_LEN:
        pat, td, visited, leaves = median.median_string_bb(seqs, l)
    else:
        pat = None

    start = b_start if b_start is not None else g_start
    src = "brute_force_motif" if b_start is not None else "greedy_motif_search"
    mers = [s[p - 1:p - 1 + l] for s, p in zip(seqs, start)]  # 1-based -> slice
    out.append(f"start vector ({src}, 1-based): {tuple(start)}")
    out.append(f"consensus: {motif.consensus(mers)}")
    out.append(f"consensus score: {motif.consensus_score(seqs, start, l)}")
    out.append(f"greedy score: {g_score}")
    if b_score is not None:
        out.append(f"brute-force score: {b_score}")
    else:
        out.append(f"brute-force score: skipped ({_fmt(n_vec)} start vectors exceeds limit "
                   f"{_fmt(MAX_BF_MOTIF_VECTORS)})")
    if pat is None:
        out.append(f"median string: skipped (motif_len {l} exceeds limit {MAX_MEDIAN_LEN})")
    else:
        out.append(f"median string: {pat}")
        out.append(f"total distance: {td}")
        out.append(f"vertices visited: {visited} / {(4 ** (l + 1) - 1) // 3}")
        out.append(f"leaves examined: {leaves} / {4 ** l}")
        if b_score is not None:
            out.append(f"equivalence (score = t*l - distance): "
                       f"{'yes' if b_score == t * l - td else 'NO'}")
        else:
            out.append(f"optimal score via equivalence (t*l - distance): {t * l - td}")
    return out


def _stage6(permutation) -> list:
    out = ["[6] Rearrangement demo"]
    if permutation is not None:
        perm, label = tuple(int(x) for x in permutation), "--permutation option"
    else:
        text = _read_data("permutation.txt")
        if text is None:
            perm, label = DEFAULT_PERMUTATION, "built-in default"
        else:
            perm, label = tuple(int(x) for x in re.findall(r"-?\d+", text)), "data/permutation.txt"
    out.append(f"source: {label}")
    n = len(perm)
    if n == 0 or sorted(perm) != list(range(1, n + 1)):
        out.append(f"permutation: {perm}")
        out.append("skipped: not a permutation of 1..n")
        return out
    out.append(f"permutation: {perm}")

    d = None
    if n <= MAX_BFS_N:
        d = rearr.bfs_distances(n)[perm]
        out.append(f"BFS exact distance: {d}")
    else:
        out.append(f"BFS exact distance: skipped (n={n} exceeds limit {MAX_BFS_N})")

    steps = rearr.simple_reversal_sort(perm)  # [((i, j), permutation_after), ...]
    out.append("simple_reversal_sort:")
    out.append(" ".join(f"p({i},{j})" for (i, j), _ in steps) if steps else "(already sorted)")
    out.append(f"steps: {len(steps)}")
    if d is None:
        out.append("approximation ratio: n/a (exact distance skipped)")
    elif d == 0:
        out.append("approximation ratio: n/a (distance 0)")
    else:
        out.append(f"approximation ratio: {len(steps)} / {d} = {round(len(steps) / d, 3)}")
    out.append(f"pancake_sort({perm}): {rearr.pancake_sort(perm)}")
    return out


# ------------------------------------------------------------- public API ---
def run_pipeline(fasta_text, enzyme, cut_offset=1, motif_len=4, window=20,
                 permutation=None, input_label="input.fasta") -> str:
    enzyme = (enzyme or "").strip().upper()
    records = dna.parse_fasta(fasta_text or "")

    seq = next(iter(records.values()), None)          # stages 2-4 use the first record
    sites = dna.find_sites(seq, enzyme) if (seq and enzyme) else []   # 1-based
    X = []
    if seq:
        # 1-based site start p -> 0-based start p-1 -> cut at p-1+cut_offset
        cuts = sorted({p - 1 + cut_offset for p in sites if 0 < p - 1 + cut_offset < len(seq)})
        X = [0] + cuts + [len(seq)]

    header = [
        "BioKit report",
        "=============",
        f"input: {input_label}",
        f"enzyme={enzyme} cut_offset={cut_offset} motif_len={motif_len} window={window}",
        f"records: {len(records)}",
    ]
    blocks = [
        header,
        _stage1(records, window),
        _stage2(seq, enzyme, sites),
        _stage3(seq, enzyme, cut_offset),
        _stage4(seq, X),
        _stage5(records, motif_len),
        _stage6(permutation),
        ["end of report"],
    ]
    return "\n\n".join("\n".join(b) for b in blocks) + "\n"


def generate_report_file(path, fasta_text, enzyme, cut_offset=1, motif_len=4,
                         window=20, permutation=None, input_label="input.fasta") -> None:
    text = run_pipeline(fasta_text, enzyme, cut_offset, motif_len, window,
                        permutation, input_label)
    # newline="\n" -> identical bytes on Windows and Linux
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)