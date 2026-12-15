COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def complement(seq: str) -> str:
    """Return the uppercase base-wise complement (A<->T, C<->G); characters other than ACGT are kept unchanged."""
    return "".join(COMPLEMENT.get(c, c) for c in seq.upper())


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of seq (uppercase). Non-ACGT characters are kept unchanged."""
    return complement(seq)[::-1]


def gc_content(seq: str) -> float:
    """Return the fraction (0.0-1.0) of C/G bases in seq; 0.0 for an empty sequence."""
    s = seq.upper()
    if not s:
        return 0.0
    count = sum(1 for c in s if c in "CG")
    return count / len(s)


def hydrogen_bonds(seq: str) -> int:
    """Return the hydrogen-bond count of seq (A/T = 2, C/G = 3); other characters count 0."""
    total = 0
    for c in seq.upper():
        if c in "AT":
            total += 2
        elif c in "CG":
            total += 3
    return total


def is_palindromic_site(seq: str) -> bool:
    """Return True if site equals its own reverse complement. Empty or non-ACGT input returns False."""
    s = seq.upper()
    if not s or any(c not in COMPLEMENT for c in s):
        return False
    return s == reverse_complement(s)


def find_sites(seq: str, site: str) -> list[int]:
    """Return 1-based start positions of every (possibly overlapping) occurrence of site in seq (case-insensitive).

    Empty seq/site or a site longer than seq returns []."""
    s = seq.upper()
    pat = site.upper()
    if not s or not pat or len(pat) > len(s):
        return []
    m = len(pat)
    return [i + 1 for i in range(len(s) - m + 1) if s[i:i + m] == pat]


def most_gc_rich_window(seq: str, window: int) -> tuple[int, str, float]:
    """Return (start, window, gc) of the first window of length `window` with the highest GC fraction.

    NOTE: start is 0-based. If window >= len(seq) the whole sequence is returned; empty seq or window <= 0 gives (0, '', 0.0)."""
    s = seq.upper()
    if not s or window <= 0:
        return 0, "", 0.0
    if window >= len(s):
        return 0, s, gc_content(s)

    best_idx = 0
    best_win = s[:window]
    best_gc = gc_content(best_win)

    for i in range(1, len(s) - window + 1):
        w = s[i:i + window]
        gc = gc_content(w)
        if gc > best_gc:
            best_idx, best_win, best_gc = i, w, gc

    return best_idx, best_win, best_gc



def parse_fasta(text: str) -> dict:
    """Parse FASTA text into {record name (first header word): uppercase sequence}.

    Multi-line sequences are joined. Raises ValueError for an empty header, a sequence before any header, or a duplicate record name."""
    records = {}
    current_name = None
    current_sequence = []

    for line in text.splitlines():
        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):
            if current_name is not None:
                records[current_name] = "".join(current_sequence)

            header = line[1:].strip()

            if not header:
                raise ValueError("FASTA header cannot be empty")

            current_name = header.split()[0]
            current_sequence = []

            if current_name in records:
                raise ValueError(f"Duplicate FASTA record: {current_name}")

        else:
            if current_name is None:
                raise ValueError("FASTA sequence found before header")

            current_sequence.append("".join(line.split()).upper())

    if current_name is not None:
        records[current_name] = "".join(current_sequence)

    return records



def storage_mb(seq_or_len: str | int, bits_per_base: int = 2) -> float:
    """Return megabytes needed to store a genome of the given length (or len(str)) at bits_per_base bits per base.

    Returns 0.0 for a non-positive length or bits_per_base."""
    n = len(seq_or_len) if isinstance(seq_or_len, str) else int(seq_or_len)
    if n <= 0 or bits_per_base <= 0:
        return 0.0
    return (n * bits_per_base) / (8 * 1e6)

