# BioKit contract

Keep this file in sync with the code. Run `python -m unittest discover -s tests` before changing any contract below.

## Ownership
Fill in names before submission (the code cannot tell who owns what).

| Component | Primary owner | Secondary reviewer |
|---|---|---|
| lab1_dna.py | _name_ | _name_ |
| lab2_ops.py | _name_ | _name_ |
| lab3_pdp_brute.py | _name_ | _name_ |
| lab4_pdp_bb.py | _name_ | _name_ |
| lab5_motif_score.py | _name_ | _name_ |
| lab6_motif_search.py | _name_ | _name_ |
| lab7_rearrangements.py | _name_ | _name_ |
| pipeline.py | _name_ | _name_ |
| repl.py | _name_ | _name_ |
| cli.py | _name_ | _name_ |
| tests/, packaging, contract.md, data/ | _name_ | _name_ |

## 1. Function contracts
Algorithm modules never print or read stdin; they return values. The REPL, CLI and UI only call these functions.

**Indexing rules (the part that is easy to get wrong):**
- Positions returned to users are **1-based**: `find_sites`, `nearest_windows`, the `brute_force_motif` start tuple, `consensus_score` start vector, `reverse(p, i, j)` (inclusive), reversal moves `(i, j)`, and all positions printed by the CLI and the report.
- `most_gc_rich_window` returns a **0-based** start (the pipeline and CLI add 1 when printing).
- Restriction-map coordinates (PDP: `brute_force_pdp`, `partial_digest`, `spdp`, `mirror`) are **0-based** cut coordinates starting at 0.
- `digest(..., cut_offset)`: offset of the cut inside the site, 0-based (EcoRI G^AATTC = 1).
- Sequences are case-insensitive; functions return uppercase.

### lab1_dna.py

| Function | Signature | Contract |
|---|---|---|
| `complement` | `complement(seq: str) -> str` | Return the uppercase base-wise complement (A<->T, C<->G); characters other than ACGT are kept unchanged. |
| `find_sites` | `find_sites(seq: str, site: str) -> list[int]` | Return 1-based start positions of every (possibly overlapping) occurrence of site in seq (case-insensitive). Empty seq/site or a site longer than seq returns []. |
| `gc_content` | `gc_content(seq: str) -> float` | Return the fraction (0.0-1.0) of C/G bases in seq; 0.0 for an empty sequence. |
| `hydrogen_bonds` | `hydrogen_bonds(seq: str) -> int` | Return the hydrogen-bond count of seq (A/T = 2, C/G = 3); other characters count 0. |
| `is_palindromic_site` | `is_palindromic_site(seq: str) -> bool` | Return True if site equals its own reverse complement. Empty or non-ACGT input returns False. |
| `most_gc_rich_window` | `most_gc_rich_window(seq: str, window: int) -> tuple[int, str, float]` | Return (start, window, gc) of the first window of length `window` with the highest GC fraction. NOTE: start is 0-based. If window >= len(seq) the whole sequence is returned; empty seq or window <= 0 gives (0, '', 0.0). |
| `parse_fasta` | `parse_fasta(text: str) -> dict` | Parse FASTA text into {record name (first header word): uppercase sequence}. Multi-line sequences are joined. Raises ValueError for an empty header, a sequence before any header, or a duplicate record name. |
| `reverse_complement` | `reverse_complement(seq: str) -> str` | Return the reverse complement of seq (uppercase). Non-ACGT characters are kept unchanged. |
| `storage_mb` | `storage_mb(seq_or_len: str \| int, bits_per_base: int = 2) -> float` | Return megabytes needed to store a genome of the given length (or len(str)) at bits_per_base bits per base. Returns 0.0 for a non-positive length or bits_per_base. |

### lab2_ops.py

| Function | Signature | Contract |
|---|---|---|
| `classify` | `classify(orig: str, mut: str) -> str` | Classify a mutation as 'Silent', 'Missense', 'Nonsense' or 'Frameshift'. A length change that is not a multiple of 3 is a Frameshift; otherwise the translated proteins are compared. |
| `copy_doubling` | `copy_doubling(s: str, n: int) -> tuple[list[str], int]` | Make 2**n copies by doubling the pool each round. Returns (list of copies, number of rounds = n). Raises ValueError if n < 0. |
| `copy_sequential` | `copy_sequential(s: str, n: int) -> tuple[list[str], int]` | Make 2**n copies one by one. Returns (list of copies, number of copy operations = 2**n). Raises ValueError if n < 0. |
| `cycles_needed` | `cycles_needed(target: float, efficiency: float = 1.0) -> int` | Return the smallest number of PCR cycles producing at least `target` copies (0 if target <= 1). Raises ValueError if efficiency <= 0 and target > 1. |
| `digest` | `digest(seq: str, site: str, cut_offset: int = 1) -> list[str]` | Cut seq at every occurrence of site and return the fragments in order. cut_offset is the 0-based cut position inside the site (EcoRI G^AATTC = 1). No site gives [seq]; an empty seq gives []. |
| `pcr_copies` | `pcr_copies(cycles: int, efficiency: float = 1.0) -> float` | Return (1 + efficiency) ** cycles, the expected number of copies per template. Raises ValueError if cycles < 0. |
| `transcribe` | `transcribe(dna: str) -> str` | Return the uppercase mRNA of a DNA string (T -> U). |
| `translate` | `translate(mrna: str) -> str` | Translate from the first ATG (U is treated as T) until a stop codon; return the one-letter protein string. Returns '' if there is no ATG; an incomplete trailing codon is ignored; unknown codons give 'X'. |

### lab3_pdp_brute.py

| Function | Signature | Contract |
|---|---|---|
| `brute_force_pdp` | `brute_force_pdp(L: list[int]) -> list[list[int]]` | Find all 0-based site sets X whose pairwise distance multiset equals L. Returns a canonically sorted list of solutions. Edge cases: - Empty L or invalid multiset length m != n*(n-1)/2: returns []. |
| `delta_multiset` | `delta_multiset(X: list[int]) -> collections.Counter` | Return the pairwise distance multiset of coordinates in X as a Counter. |
| `mirror` | `mirror(X: list[int]) -> list[int]` | Return the reflection of 0-based site positions X across max(X). Returns [] for empty X. |
| `n_from_len` | `n_from_len(m: int) -> int \| None` | Return n such that n * (n - 1) // 2 == m, or None if no integer n exists. |

### lab4_pdp_bb.py

| Function | Signature | Contract |
|---|---|---|
| `distances` | `distances(y: int, X: list[int]) -> collections.Counter` | Return the multiset of distances from point y to every point in X. |
| `partial_digest` | `partial_digest(L: list[int]) -> tuple[list[list[int]], dict[str, int]]` | Reconstruct all 0-based restriction maps from distance multiset L using branch-and-bound. Returns (sorted_solutions, stats) where stats has keys 'calls' and 'tested'. Edge case: - Empty L: returns ([], {'calls': 0, 'tested': 0}). |
| `spdp` | `spdp(gamma: list[int], lam: list[int]) -> tuple[int, list[tuple[int, int]], list[list[int]]]` | Solve the simplified partial digest problem from endpoint distances gamma and adjacent lengths lam. Returns (w, pairs, sorted_solutions). Edge case: - Empty gamma or odd length gamma: returns (0, [], []). |

### lab5_motif_score.py

| Function | Signature | Contract |
|---|---|---|
| `brute_force_motif` | `brute_force_motif(dna: list[str], l: int) -> tuple[tuple[int, ...] \| None, int]` | Exhaustive motif search returning (1-based start tuple, best score). Edge cases: - Empty dna, l <= 0, or l > shortest sequence length: returns (None, 0). |
| `consensus` | `consensus(sub: list[str]) -> str` | Return the consensus string of aligned motif substrings. Ties are broken deterministically in A, C, G, T order. Returns "" for empty input. |
| `consensus_score` | `consensus_score(dna: list[str], s: list[int] \| tuple[int, ...], l: int) -> int` | Return the motif score for 1-based start positions `s` of length `l` across `dna`. Returns 0 if inputs are empty, l <= 0, or any window is out of bounds. |
| `greedy_motif_search` | `greedy_motif_search(dna: list[str], l: int) -> list[str]` | Greedy motif search over uppercase sequences; returns one chosen l-mer per sequence. Edge cases: - Empty dna, l <= 0, or l > shortest sequence length: returns []. - Single sequence: returns [first l-mer]. |
| `info_content` | `info_content(counts: list[int]) -> float` | Return column information content in bits (2 - entropy). Returns 0.0 if sum(counts) <= 0. |
| `profile` | `profile(sub: list[str]) -> dict[str, list[int]]` | Return base-count profile dict for aligned uppercase motif substrings. Returns empty count lists for empty input. |
| `score` | `score(sub: list[str]) -> int` | Return the consensus match score of aligned motif substrings. Returns 0 for empty input. |
| `windows` | `windows(s: str, l: int) -> list[str]` | Return all length-l substrings of s (uppercase). Returns [] if l <= 0 or l > len(s). |

### lab6_motif_search.py

| Function | Signature | Contract |
|---|---|---|
| `brute_force_median` | `brute_force_median(dna: list, l: int) -> tuple` | Exhaustively search all 4**l patterns; return (best pattern, its total distance), first in lexicographic order on ties. Returns ('', 0) when dna is empty or l <= 0. |
| `hamming` | `hamming(a: str, b: str) -> int` | Return the number of positions where a and b differ (compares up to the shorter length). |
| `median_string_bb` | `median_string_bb(dna: list, l: int) -> tuple` | Branch-and-bound median string search. Returns (pattern, total_distance, vertices_visited, leaves_examined); ('', 0, 0, 0) if l is larger than the shortest sequence. |
| `nearest_windows` | `nearest_windows(v: str, dna: list) -> list` | For each sequence return the 1-based start of its window closest to v (leftmost on ties). |
| `total_distance` | `total_distance(w: str, dna: list) -> int` | Return the sum over sequences in dna of the minimum Hamming distance between w and any window of that length. A sequence shorter than w contributes 0. |

### lab7_rearrangements.py

| Function | Signature | Contract |
|---|---|---|
| `bfs_distances` | `bfs_distances(n: int, prefix_only: bool = False) -> dict` | BFS from the identity permutation of 1..n; return {permutation: minimum number of reversals}. With prefix_only=True only prefix reversals (pancake flips) are allowed. |
| `pancake_sort` | `pancake_sort(p) -> list` | Sort p with prefix reversals; return the list of flip sizes (prefix lengths) used. |
| `reverse` | `reverse(p, i: int, j: int)` | Return a new tuple with the 1-based inclusive segment p[i..j] reversed. The input is not modified. |
| `simple_reversal_sort` | `simple_reversal_sort(p) -> list` | Sort p by placing 1, 2, 3, ... in turn. Returns [((i, j), permutation_after), ...]; [] if already sorted. |

### parallel.py (Bonus A)

Each function returns exactly what its serial counterpart returns; `--jobs` selects the number of worker processes.

| Function | Signature | Contract |
|---|---|---|
| `bfs_distances_parallel` | `bfs_distances_parallel(n: int, jobs: int) -> dict` | Same `{permutation: minimum reversals}` dict as `lab7_rearrangements.bfs_distances(n)`, using level-synchronous BFS. |
| `brute_force_motif_parallel` | `brute_force_motif_parallel(dna, l: int, jobs: int) -> tuple` | Same `(1-based start tuple, best score)` as `lab5_motif_score.brute_force_motif`, including tie-breaking. |
| `brute_force_pdp_parallel` | `brute_force_pdp_parallel(L, jobs: int) -> list[list[int]]` | Same canonically sorted 0-based solutions as `lab3_pdp_brute.brute_force_pdp(L)`. |

### pipeline.py

| Function | Signature | Contract |
|---|---|---|
| `generate_report_file` | `generate_report_file(path, fasta_text, enzyme, cut_offset=1, motif_len=4, window=20, permutation=None, input_label="input.fasta")` | Run the pipeline and write the report with `\n` newlines (byte-identical across platforms). |
| `run_pipeline` | `run_pipeline(fasta_text, enzyme, cut_offset=1, motif_len=4, window=20, permutation=None, input_label="input.fasta") -> str` | Return the six-stage `report.txt` text. Deterministic for identical input. |

Also: `lab5_motif_score.score`, `consensus`, `profile` are registered under lab5; `biotoolkit.cli.main(argv)` is the CLI entry point (`toolkit`), `biotoolkit.repl.main()` the REPL (`biotoolkit`), `biotoolkit.biotoolkit_gui` the Tkinter GUI (Bonus B).

## 2. Edge cases
| Situation | Behaviour |
|---|---|
| Empty DNA | `complement`/`reverse_complement` -> `""`; `gc_content` -> `0.0`; `hydrogen_bonds` -> `0`; `find_sites`, `digest` -> `[]`; `translate` -> `""`; `most_gc_rich_window` -> `(0, "", 0.0)`; `parse_fasta("")` -> `{}`. |
| Lowercase bases | Accepted everywhere and uppercased (FASTA records too). |
| Non-ACGT characters | Library functions keep them (`complement`) or ignore them (`gc_content`, `hydrogen_bonds`); `is_palindromic_site` -> `False`; `translate` gives `X` for an unknown codon. The CLI validates and rejects them (exit code 1, `Error: ...`); it also rejects `U`. |
| Incomplete trailing codon | Ignored by `translate`. |
| No ATG | `translate` -> `""`. |
| Empty distance multiset | `brute_force_pdp([])` -> `[]`; `partial_digest([])` -> `([], {"calls": 0, "tested": 0})`; `delta_multiset([])` -> empty Counter. |
| Length not n(n-1)/2 | `n_from_len` -> `None`; PDP solvers -> no solutions. |
| Permutation of length 1 | Already sorted: `simple_reversal_sort` and `pancake_sort` -> `[]`; `bfs_distances(1)` -> `{(1,): 0}`. |
| Motif length > shortest sequence | `greedy_motif_search` -> `[]`; `brute_force_motif` -> `(None, 0)`; `median_string_bb` -> `("", 0, 0, 0)`; CLI exits with an error; the pipeline prints `skipped`. |
| Enzyme with zero cuts | `find_sites` -> `[]`; `digest` -> `[seq]`; pipeline stage 4 prints `skipped: zero cut sites`. |
| Invalid FASTA | `parse_fasta` raises `ValueError` (empty header, sequence before header, duplicate record). |
| Negative PCR cycles / copy count | `ValueError`. |

## 3. Changes from the supplied labs
The original lab submissions are not in this repository, so this lists the integration conventions that the code follows. **Compare with your own lab versions and add any other change before submission.**
- Position conventions are unified as described in section 1; `find_sites` returns 1-based positions and `most_gc_rich_window` a 0-based one.
- `partial_digest` returns `(solutions, {"calls", "tested"})` so the CLI and pipeline can show search statistics.
- `consensus_score` and `brute_force_motif` use 1-based start vectors.
- `median_string_bb` returns visited vertices and examined leaves in addition to the pattern and distance.
- Docstrings were added to every function exposed in the REPL (`help <name>` shows signature and documentation).

## 4. Pipeline notes
- Stages: [1] FASTA summary, [2] restriction sites, [3] digest fragments, [4] partial digest, [5] motif analysis, [6] rearrangements, then `end of report`.
- Stages 2-4 use the **first** FASTA record.
- **Coordinate formula for X:** a 1-based site start `p` becomes a cut at `p - 1 + cut_offset`; keeping only cuts with `0 < cut < len(seq)`, `X = [0] + sorted(unique cuts) + [len(seq)]`. `L` is the sorted delta multiset of `X`. Stage 4 checks that `X` is among the recovered solutions.
- Stage 5 uses the input FASTA if it has at least two non-empty records, otherwise `data/motif_example.txt`. The report states the source. The check `score = t*l - median distance` is printed as `equivalence`.
- Stage 6 uses `--permutation` if given, otherwise `data/permutation.txt`, otherwise `(6, 1, 2, 3, 4, 5)`.
- **Safety limits** (the stage prints `skipped: ...` instead of running): brute-force PDP > 2,000,000 candidates; backtracking PDP > 30 points; brute-force motif > 2,000,000 start vectors; median string length > 8; BFS distance for n > 8. The CLI limits motif length to 12 and the UI to 8.
- **Determinism:** no timestamps, random numbers, absolute paths or machine-specific data. `input:` shows only the file name. Same input gives a byte-identical report.
- `data/` is read from the current directory first, then from the repository root, so run the CLI from the repository root.

## 5. Known gaps
- Bonus A (parallel execution) is implemented in `parallel.py` for brute-force PDP, brute-force motif search and Lab 7 BFS distances; it is exposed through `--jobs` on the CLI and the pipeline stays serial so the report is unchanged.
- Bonus B (Tkinter GUI) is implemented in `biotoolkit_gui.py` (`python -m biotoolkit.biotoolkit_gui`). The `ui/` directory is still an extra web interface.
- The REPL has no operators, indexing or attribute access by design (it evaluates an allowlisted AST, never `eval`); `place` (internal PDP helper) is not exposed.
- The CLI `translate`/`mutate` reject RNA (`U`); the library functions accept it.
- `hamming` compares only up to the shorter string and does not check equal length.
- `brute_force_pdp` does not return how many candidates it tested; the pipeline computes that count itself.
- Owner names above still need to be filled in.
