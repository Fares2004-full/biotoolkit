"""TODO (tests owner) — unittest tests for pipeline / REPL / CLI.

  * run_pipeline output contains all six sections in the fixed order.
  * DETERMINISM: two runs on the same input are byte-identical; no absolute path or timestamp in text.
  * Enzyme with zero cuts does not crash.
  * Input FASTA with < 2 records falls back to data/motif_example.txt.
  * Explicit `permutation` argument overrides data/permutation.txt.
  * REPL: `set x = ...` then use x; `ls`; `help <name>`; unknown name / attribute access / import rejected
    (proves no raw eval).
  * CLI: `mutate` calls classify(original, mutated); `pipeline` writes report.txt.
"""
