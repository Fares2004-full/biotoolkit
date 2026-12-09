"""TODO (tests owner) — unittest tests for Labs 1-7 (unittest ONLY, not pytest).

For every lab: at least one normal case and the edge cases below.
  Lab 1: complement/reverse_complement, gc_content (empty seq, lowercase, non-ACGT),
         hydrogen_bonds, find_sites is 1-BASED, parse_fasta multi-line, most_gc_rich_window
  Lab 2: translate with incomplete trailing codon, classify cases, digest with zero cuts,
         pcr_copies / cycles_needed
  Lab 3/4: delta_multiset preserves duplicates (Counter), empty multiset, brute force == backtracking,
           mirror is also a solution
  Lab 5/6: profile/consensus/score, motif length > shortest sequence, hamming, B&B == brute force median
  Lab 7: reverse (1-based inclusive), permutation of length 1, bfs_distances vs simple_reversal_sort
         (approximation ratio), pancake_sort result is sorted
Run:  python -m unittest discover -s tests -v
"""
