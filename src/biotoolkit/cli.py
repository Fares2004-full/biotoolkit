"""TODO (CLI owner) — command-line interface.  Entry point: main()  (console script `toolkit`).

WHAT TO BUILD  (argparse, one subparser per command)
  fasta         <file>                               per-record length + GC content
  translate     <seq>                                transcribe/translate (from first ATG)
  mutate        <original> <mutated>                 prints lab2_ops.classify(original, mutated)
                                                     (does NOT generate mutations)
  digest        <seq> --enzyme SITE [--cut-offset 1] fragments + lengths
  pdp-brute     <lengths...>                         brute-force PDP on a distance multiset
  pdp-bb        <lengths...>                         backtracking PDP, prints solutions + stats
  motif-score   --seqs ... --start ... -l LEN        profile, consensus, score (starts are 1-based)
  motif-search  --seqs ... -l LEN                    greedy + brute force + median string B&B
  reversals     <perm...>                            simple reversal sort steps + BFS distance
  pancake       <perm...>                            pancake flips
  pipeline      --fasta F --enzyme SITE [--cut-offset 1] [--motif-len 4] [--window 20]
                [--permutation "3 1 4 2"] [--output report.txt]

RULES
  * Only call the lab modules and pipeline.run_pipeline — no algorithm logic here.
  * Output must be deterministic (sorted solutions).
  * Friendly error + non-zero exit code for bad input or NotImplementedError.
"""
