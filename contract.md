# BioKit contract

TODO (everyone): fill the owners, then keep this file in sync with the code.

## Ownership
| Component | Primary owner | Secondary reviewer |
|---|---|---|
| lab1_dna.py | TBD | TBD |
| lab2_ops.py | TBD | TBD |
| lab3_pdp_brute.py | TBD | TBD |
| lab4_pdp_bb.py | TBD | TBD |
| lab5_motif_score.py | TBD | TBD |
| lab6_motif_search.py | TBD | TBD |
| lab7_rearrangements.py | TBD | TBD |
| pipeline.py | TBD | TBD |
| repl.py | TBD | TBD |
| cli.py | TBD | TBD |
| tests/, packaging, contract.md, data/ | TBD | TBD |

## TODO sections to write
1. **Function contracts** — for every function: arguments, return shape, indexing (1-based vs 0-based).
2. **Edge cases** — empty DNA, lowercase, non-ACGT, incomplete codon, empty multiset, permutation of length 1,
   motif length > shortest sequence, zero cuts: what each function returns.
3. **Changes from the supplied labs** — anything modified when integrating (e.g. find_sites made 1-based).
4. **Pipeline notes** — coordinate formula for X, safety limits, anything added to the report.
5. **Known gaps** — what is not implemented yet.
