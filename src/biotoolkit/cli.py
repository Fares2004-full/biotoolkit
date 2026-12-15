
import argparse
import os
import sys
from math import comb

from biotoolkit import lab1_dna, lab2_ops, lab3_pdp_brute, lab4_pdp_bb, lab5_motif_score, lab6_motif_search, lab7_rearrangements, parallel

DNA_LETTERS = set("ACGT")
MAX_BRUTE_COMBOS = 2_000_000
MAX_EXACT_BFS_N = 8
MAX_MOTIF_LEN = 12


class CliError(ValueError):
    """Raised when user input is invalid."""


def _clean_dna(text, what="sequence"):
    seq = text.strip().upper()
    if not seq:
        raise CliError(f"{what} is empty")
    bad = sorted(set(seq) - DNA_LETTERS)
    if bad:
        raise CliError(f"{what} contains invalid characters: {' '.join(bad)} (only A, C, G, T allowed)")
    return seq


def _read_file(path):
    try:
        with open(path, encoding="utf-8") as handle:
            return handle.read()
    except OSError as error:
        raise CliError(f"cannot read file '{path}': {error.strerror}")


def _check_permutation(values):
    n = len(values)
    if sorted(values) != list(range(1, n + 1)):
        raise CliError(f"not a valid permutation of 1..{n}: {' '.join(map(str, values))}")
    return tuple(values)


def _check_distances(values):
    if any(v <= 0 for v in values):
        raise CliError("distances must be positive integers")
    if lab3_pdp_brute.n_from_len(len(values)) is None:
        raise CliError(f"{len(values)} distances cannot come from any point set (need n(n-1)/2 values)")
    return list(values)


def _search_size(seqs, l):
    size = 1
    for s in seqs:
        size *= len(s) - l + 1
    return size


def _fmt_points(points):
    return "{" + ", ".join(map(str, points)) + "}"


def cmd_fasta(args):
    records = lab1_dna.parse_fasta(_read_file(args.file))
    if not records:
        raise CliError("no FASTA records found")
    lines = [f"records: {len(records)}"]
    for name, seq in records.items():
        seq = seq.upper()
        gc = f"{lab1_dna.gc_content(seq) * 100:.2f}%" if seq else "n/a"
        lines.append(f"{name}: length={len(seq)} GC={gc}")
    return "\n".join(lines)


def cmd_translate(args):
    dna = _clean_dna(args.sequence)
    rna = lab2_ops.transcribe(dna)
    protein = lab2_ops.translate(rna)
    lines = [f"RNA:     {rna}"]
    lines.append(f"Protein: {protein}" if protein else "Protein: (no ATG start codon found)")
    return "\n".join(lines)


def cmd_mutate(args):
    original = _clean_dna(args.original, "original")
    mutated = _clean_dna(args.mutated, "mutated")
    return f"Effect: {lab2_ops.classify(original, mutated)}"


def cmd_digest(args):
    seq = _clean_dna(args.sequence)
    site = _clean_dna(args.enzyme, "enzyme site")
    if not 0 <= args.cut_offset <= len(site):
        raise CliError(f"--cut-offset must be between 0 and {len(site)}")
    sites = lab1_dna.find_sites(seq, site)
    fragments = lab2_ops.digest(seq, site, args.cut_offset)
    lines = [f"Sites (1-based): {' '.join(map(str, sites)) if sites else 'none'}"]
    lines.append(f"Fragments ({len(fragments)}):")
    for number, frag in enumerate(fragments, start=1):
        lines.append(f"  {number}: {frag} (length {len(frag)})")
    return "\n".join(lines)


def cmd_pdp_brute(args):
    lengths = _check_distances(args.distances)
    n = lab3_pdp_brute.n_from_len(len(lengths))
    candidates = len({v for v in lengths if v < max(lengths)})
    if comb(candidates, n - 2) > MAX_BRUTE_COMBOS:
        raise CliError("input too large for brute force; use pdp-bb instead")
    # solutions = sorted(lab3_pdp_brute.brute_force_pdp(lengths))
    # parallel implementation
    solutions = sorted(parallel.brute_force_pdp_parallel(lengths, args.jobs))
    lines = [f"Points: {n}", f"Solutions: {len(solutions)}"]
    lines += [f"  {_fmt_points(x)}" for x in solutions]
    return "\n".join(lines)


def cmd_pdp_bb(args):
    lengths = _check_distances(args.distances)
    solutions, stats = lab4_pdp_bb.partial_digest(lengths)
    solutions = sorted(solutions)
    lines = [f"Points: {lab3_pdp_brute.n_from_len(len(lengths))}", f"Solutions: {len(solutions)}"]
    lines += [f"  {_fmt_points(x)}" for x in solutions]
    lines.append(f"Search: calls={stats['calls']} tested={stats['tested']}")
    return "\n".join(lines)


def cmd_motif_score(args):
    seqs = [_clean_dna(s, "sequence") for s in args.seqs]
    if len(args.start) != len(seqs):
        raise CliError("--start needs exactly one position per sequence")
    l = args.length
    if l < 1:
        raise CliError("-l must be at least 1")
    motifs = []
    for number, (seq, pos) in enumerate(zip(seqs, args.start), start=1):
        if not 1 <= pos <= len(seq) - l + 1:
            raise CliError(f"start {pos} is out of range for sequence {number} (valid: 1..{len(seq) - l + 1})")
        motifs.append(seq[pos - 1:pos - 1 + l])
    prof = lab5_motif_score.profile(motifs)
    lines = ["Motifs: " + " ".join(motifs), "Profile:"]
    for base in "ACGT":
        lines.append(f"  {base}: {' '.join(map(str, prof[base]))}")
    lines.append(f"Consensus: {lab5_motif_score.consensus(motifs)}")
    lines.append(f"Score: {lab5_motif_score.score(motifs)}")
    info = [lab5_motif_score.info_content([prof[b][i] for b in "ACGT"]) for i in range(l)]
    lines.append("Information content per column: " + " ".join(f"{v:.3f}" for v in info))
    return "\n".join(lines)


def cmd_motif_search(args):
    seqs = [_clean_dna(s, "sequence") for s in args.seqs]
    l = args.length
    if len(seqs) < 2:
        raise CliError("motif search needs at least two sequences")
    shortest = min(len(s) for s in seqs)
    if not 1 <= l <= shortest:
        raise CliError(f"-l must be between 1 and the shortest sequence length ({shortest})")
    if l > MAX_MOTIF_LEN:
        raise CliError(f"-l is too large (max {MAX_MOTIF_LEN})")
    greedy = lab5_motif_score.greedy_motif_search(seqs, l)
    lines = [f"Greedy: motifs={' '.join(greedy)} consensus={lab5_motif_score.consensus(greedy)} "
             f"score={lab5_motif_score.score(greedy)}"]
    if _search_size(seqs, l) <= MAX_BRUTE_COMBOS:
        # starts, best = lab5_motif_score.brute_force_motif(seqs, l)
        # parallel
        starts, best = parallel.brute_force_motif_parallel(seqs, l, args.jobs)
        lines.append(f"Brute force: starts(1-based)={' '.join(map(str, starts))} score={best}")
    else:
        lines.append("Brute force: skipped (search space too large)")
    word, dist, visited, leaves = lab6_motif_search.median_string_bb(seqs, l)
    lines.append(f"Median string (branch and bound): {word} total_distance={dist} "
                 f"vertices={visited} leaves={leaves}")
    near = lab6_motif_search.nearest_windows(word, seqs)
    lines.append("Nearest windows (1-based): " + " ".join(map(str, near)))
    return "\n".join(lines)


def cmd_reversals(args):
    perm = _check_permutation(args.permutation)
    steps = lab7_rearrangements.simple_reversal_sort(perm)
    lines = [f"Start: {' '.join(map(str, perm))}"]
    for number, ((i, j), state) in enumerate(steps, start=1):
        lines.append(f"  step {number}: reverse({i},{j}) -> {' '.join(map(str, state))}")
    lines.append(f"Reversals used: {len(steps)}")
    if len(perm) <= MAX_EXACT_BFS_N:
        # exact = lab7_rearrangements.bfs_distances(len(perm))[perm]
        # paralle
        exact = parallel.bfs_distances_parallel(len(perm), args.jobs)[perm]
        ratio = f"{len(steps) / exact:.2f}" if exact else "n/a (already sorted)"
        lines.append(f"Exact reversal distance (BFS): {exact}")
        lines.append(f"Approximation ratio: {ratio}")
    else:
        lines.append(f"Exact distance: skipped (length > {MAX_EXACT_BFS_N})")
    return "\n".join(lines)


def cmd_pancake(args):
    perm = _check_permutation(args.permutation)
    flips = lab7_rearrangements.pancake_sort(perm)
    lines = [f"Start: {' '.join(map(str, perm))}"]
    state = perm
    for number, k in enumerate(flips, start=1):
        state = lab7_rearrangements.reverse(state, 1, k)
        lines.append(f"  flip {number}: prefix {k} -> {' '.join(map(str, state))}")
    lines.append(f"Flips used: {len(flips)}")
    return "\n".join(lines)


def cmd_pipeline(args):
    from biotoolkit import pipeline
    run = getattr(pipeline, "run_pipeline", None)
    if run is None:
        raise CliError("pipeline.run_pipeline is not implemented yet")
    report = run(
        _read_file(args.fasta),
        args.enzyme,
        cut_offset=args.cut_offset,
        motif_len=args.motif_len,
        window=args.window,
        permutation=_check_permutation(args.permutation) if args.permutation else None,
        input_label=os.path.basename(args.fasta),
    )
    with open(args.output, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(report if report.endswith("\n") else report + "\n")
    return f"Report written to {args.output}"


def build_parser():
    parser = argparse.ArgumentParser(prog="toolkit", description="BioKit - Integrated Bioinformatics Toolkit")
    sub = parser.add_subparsers(dest="command", required=True, metavar="<command>")

    def add(name, handler, help_text):
        p = sub.add_parser(name, help=help_text, description=help_text)
        p.set_defaults(handler=handler)
        return p

    p = add("fasta", cmd_fasta, "Length and GC content of every FASTA record")
    p.add_argument("file")

    p = add("translate", cmd_translate, "Transcribe DNA and translate from the first ATG")
    p.add_argument("sequence")

    p = add("mutate", cmd_mutate, "Classify the effect of a change (original vs mutated)")
    p.add_argument("original")
    p.add_argument("mutated")

    p = add("digest", cmd_digest, "Simulate restriction digestion")
    p.add_argument("sequence")
    p.add_argument("--enzyme", required=True, help="recognition site, e.g. GAATTC")
    p.add_argument("--cut-offset", type=int, default=1, help="0-based cut offset inside the site (default 1)")

    p = add("pdp-brute", cmd_pdp_brute, "Partial Digest Problem - brute force")
    p.add_argument("distances", nargs="+", type=int)
    p.add_argument("--jobs", type=int, default=1)

    p = add("pdp-bb", cmd_pdp_bb, "Partial Digest Problem - backtracking")
    p.add_argument("distances", nargs="+", type=int)

    p = add("motif-score", cmd_motif_score, "Profile, consensus and score for chosen motif positions")
    p.add_argument("--seqs", nargs="+", required=True)
    p.add_argument("--start", nargs="+", type=int, required=True)
    p.add_argument("-l", "--length", type=int, required=True)

    p = add("motif-search", cmd_motif_search, "Greedy, brute-force and median-string motif search")
    p.add_argument("--seqs", nargs="+", required=True)
    p.add_argument("-l", "--length", type=int, required=True)
    p.add_argument("--jobs", type=int, default=1)

    p = add("reversals", cmd_reversals, "Sort a permutation with reversals")
    p.add_argument("permutation", nargs="+", type=int)
    p.add_argument("--jobs", type=int, default=1)

    p = add("pancake", cmd_pancake, "Sort a permutation with prefix reversals")
    p.add_argument("permutation", nargs="+", type=int)

    p = add("pipeline", cmd_pipeline, "Run the complete analysis and write report.txt")
    p.add_argument("--fasta", required=True)
    p.add_argument("--enzyme", required=True)
    p.add_argument("--cut-offset", type=int, default=1)
    p.add_argument("--motif-len", type=int, default=4)
    p.add_argument("--window", type=int, default=20)
    p.add_argument("--permutation", nargs="+", type=int)
    p.add_argument("--output", default="report.txt")
    
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        print(args.handler(args))
        return 0
    except NotImplementedError as error:
        print(f"Error: not implemented yet ({error})", file=sys.stderr)
    except (CliError, ValueError) as error:
        print(f"Error: {error}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
