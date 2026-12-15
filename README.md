# BioKit — Integrated Bioinformatics Toolkit

A unified Python toolkit that integrates seven Bioinformatics Algorithm Labs into one installable package. It provides DNA sequence analysis, molecular biology operations, restriction mapping, motif discovery, and genome rearrangement algorithms through an interactive REPL, a command-line interface (CLI), and an automated analysis pipeline.

**University:** Alexandria University
**Faculty:** Faculty of Science
**Course:** Bioinformatics Algorithms
**Academic Year:** Fall 2026–2027
**Python:** 3.10+

---

## 1. Project Overview

BioKit combines the algorithms developed in Labs 1–7 into one organized, reusable package. Users reach all algorithms through three interfaces:

- **Interactive REPL:** call functions interactively and reuse variables.
- **CLI:** run individual algorithms from the terminal.
- **Analysis Pipeline:** run a complete workflow and generate a deterministic `report.txt`.

All interfaces use the same algorithm modules. Algorithm logic is kept separate from presentation and command handling.

## 2. Labs and Core Modules

| Lab | Module | Main functions |
|---|---|---|
| 1 — DNA Sequence Analysis | `lab1_dna.py` | `complement`, `reverse_complement`, `gc_content`, `hydrogen_bonds`, `is_palindromic_site`, `find_sites`, `most_gc_rich_window`, `parse_fasta`, `storage_mb` |
| 2 — DNA Operations | `lab2_ops.py` | `transcribe`, `translate`, `classify`, `pcr_copies`, `cycles_needed`, `digest`, `copy_sequential`, `copy_doubling` |
| 3 — PDP (Brute Force) | `lab3_pdp_brute.py` | `delta_multiset`, `n_from_len`, `brute_force_pdp`, `mirror` |
| 4 — PDP (Backtracking) | `lab4_pdp_bb.py` | `distances`, `partial_digest`, `place`, `spdp` |
| 5 — Motif Scoring | `lab5_motif_score.py` | `profile`, `consensus`, `score`, `info_content`, `consensus_score`, `greedy_motif_search`, `brute_force_motif` |
| 6 — Motif Search | `lab6_motif_search.py` | `hamming`, `total_distance`, `brute_force_median`, `nearest_windows`, `median_string_bb` |
| 7 — Genome Rearrangements | `lab7_rearrangements.py` | `reverse`, `simple_reversal_sort`, `bfs_distances`, `pancake_sort` |

PDP algorithms must preserve duplicate distances using `collections.Counter`, not `set`.

## 3. Interactive REPL

Start with `biotoolkit` or `python -m biotoolkit`.

| Command | Description |
|---|---|
| `help` | Lists available commands. |
| `help <name>` | Shows a function's signature and documentation. |
| `ls` | Lists variables in the current session. |
| `set <name> = <expr>` | Evaluates an allowed expression and stores the result. |
| `quit` | Exits the REPL. |

```text
biotoolkit> set seq = "ATGCGTTAGC"
biotoolkit> reverse_complement(seq)
biotoolkit> sites = find_sites(seq, "GAATTC")
biotoolkit> ls
biotoolkit> help reverse_complement
biotoolkit> quit
```

**Security requirement:** the REPL must use an explicit function registry/allowlist. It must not run user input through Python's built-in `eval`.

## 4. Command-Line Interface

```bash
toolkit <command>
```

| Command | Purpose |
|---|---|
| `fasta` | Reads and analyzes FASTA data. |
| `translate` | Transcription/translation operations. |
| `mutate` | Classifies the effect of a supplied sequence change. |
| `digest` | Simulates restriction enzyme digestion. |
| `pdp-brute` | Partial Digest Problem, brute force. |
| `pdp-bb` | Partial Digest Problem, backtracking. |
| `motif-score` | Motif profile, consensus and score. |
| `motif-search` | Motif search and median string algorithms. |
| `reversals` | Reversal-based permutation operations. |
| `pancake` | Pancake sorting. |
| `pipeline` | Runs the complete analysis workflow. |

`mutate` does not generate mutations: it receives an original and a mutated sequence and calls `lab2_ops.classify(original, mutated)`.

## 5. Complete Analysis Pipeline

```bash
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --motif-len 4 --window 20
```

Six stages, in fixed order:

1. **FASTA Summary** — parse records, lengths, GC content.
2. **Restriction Site Detection** — find sites, report 1-based positions.
3. **Digest Simulation** — generate fragments, report lengths.
4. **Partial Digest Reconstruction** — distance multiset from site coordinates; brute-force PDP; backtracking PDP; solutions and search stats; check the original arrangement is recovered.
5. **Motif Analysis** — use the input FASTA if it has ≥ 2 sequences, else `data/motif_example.txt`; greedy, brute-force, and median-string branch and bound; consensus, scores, distances, stats.
6. **Rearrangement Analysis** — `data/permutation.txt` or a supplied permutation; BFS exact reversal distance; simple reversal sort (steps and approximation ratio); pancake sort.

Output: `report.txt` with six sections in a fixed order.

**Deterministic output:** identical inputs give byte-identical reports; no timestamps, absolute paths, hostnames or locale-dependent formatting; canonically sorted solutions and multisets; seed `42` whenever randomness is used.

Single report function (called by both REPL and CLI):

```python
run_pipeline(fasta_text, enzyme, cut_offset=1, motif_len=4, window=20,
             permutation=None, input_label="input.fasta")
```

## 6. Project Structure

```text
BioKit/
├── README.md
├── .gitignore
├── pyproject.toml
├── contract.md
├── report.txt              (generated by the pipeline)
├── src/biotoolkit/
│   ├── __init__.py
│   ├── __main__.py
│   ├── repl.py
│   ├── cli.py
│   ├── pipeline.py
│   ├── lab1_dna.py
│   ├── lab2_ops.py
│   ├── lab3_pdp_brute.py
│   ├── lab4_pdp_bb.py
│   ├── lab5_motif_score.py
│   ├── lab6_motif_search.py
│   └── lab7_rearrangements.py
├── tests/
│   ├── __init__.py
│   ├── test_labs.py
│   └── test_pipeline.py
└── data/
    ├── example.fasta
    ├── motif_example.txt
    └── permutation.txt
```

## 7. Installation and Setup

Requirements: Python 3.10+, pip, no third-party runtime dependencies.

```bash
python -m pip install -e .      # registers `biotoolkit` and `toolkit`
python -m biotoolkit            # run without installing (from src/)
```

## 8. Testing

```bash
python -m unittest discover -s tests -v
```

Required edge cases: empty DNA; lowercase bases; non-ACGT characters; incomplete trailing codons; empty distance multisets; permutations of length one; motif length longer than the shortest sequence; enzymes producing zero cuts.

## 9. Technical Requirements

1. Python 3.10+, standard library only at runtime.
2. Biological coordinates are 1-based; Python indexes are 0-based; position-related functions document their convention.
3. PDP distances use `collections.Counter`.
4. Random operations use seed `42`.
5. REPL, CLI and pipeline share the same algorithm implementations.
6. Algorithm modules never read stdin or print.
7. Tests use `unittest`, not `pytest`.
8. `pip install -e .` must work.

## 10. Team Development

Every module and interface component has a primary owner and a secondary reviewer, recorded in `contract.md`.

Recommended order: integrate Labs 1–7 → validate algorithms → REPL → CLI → pipeline → regression and pipeline tests → verify installation → run the complete demonstration.

## 11. Optional Bonus Features

- **Bonus A — Parallel Search (+10%):** `concurrent.futures`/`multiprocessing` for brute-force PDP, brute-force motif search and Lab 7 distance counting. Parallel results must match serial.
- **Bonus B — GUI (+5%):** Tkinter GUI (restriction map, GC plot, motif logo, permutation diagram) reusing the core functions.

## 12. Deliverables

Seven integrated modules, REPL, CLI, pipeline, deterministic `report.txt`, automated tests, `README.md`, `contract.md`, package configuration, sample data.

**Mandatory live demonstration:** December 15, 2026.

## License

Academic team project for the Bioinformatics Algorithms course, Faculty of Science, Alexandria University.
