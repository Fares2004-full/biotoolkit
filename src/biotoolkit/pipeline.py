"""TODO (pipeline owner) — complete six-stage analysis and deterministic report.

PUBLIC API (single report generator used by REPL and CLI):
    run_pipeline(fasta_text, enzyme, cut_offset=1, motif_len=4, window=20,
                 permutation=None, input_label="input.fasta") -> str
    generate_report_file(path, **same_args) -> None      # thin wrapper doing file I/O

REPORT = six sections, fixed order, header uses `input_label` (never an absolute path):
  1. FASTA summary        parse_fasta; per-record length + GC; most GC-rich window (window size)
  2. Restriction sites    find_sites on the first record; 1-BASED positions
  3. Digest simulation    lab2_ops.digest; fragment lengths (sum must equal sequence length)
  4. Partial digest       X = [0] + [pos - 1 + cut_offset ...] + [len(seq)]; L = delta_multiset(X)
                          run brute_force_pdp AND partial_digest; print solutions (sorted) + stats;
                          state whether X (or its mirror) was recovered
  5. Motif analysis       FASTA if >= 2 records else data/motif_example.txt;
                          greedy_motif_search, brute_force_motif, median_string_bb;
                          report consensus, scores, distances, search statistics
  6. Rearrangements       data/permutation.txt or `permutation`; bfs_distances (exact),
                          simple_reversal_sort (steps + approximation ratio), pancake_sort

DETERMINISM (mandatory)
  * Identical inputs -> byte-identical text. No timestamps, absolute paths, hostnames, locale formatting.
  * Sort solutions / multisets canonically. Random seed 42 if randomness is ever used.

EDGE CASES
  * zero cut sites, empty/short sequences, motif_len > shortest sequence, permutation of length 1.
  * Add size limits (e.g. max sites for brute force) and print a clear "skipped" line instead of hanging.
"""
