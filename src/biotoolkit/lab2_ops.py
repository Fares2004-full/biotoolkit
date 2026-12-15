CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def transcribe(dna: str) -> str:
    """Return the uppercase mRNA of a DNA string (T -> U)."""
    return dna.upper().replace("T", "U")


def translate(mrna: str) -> str:
    """Translate from the first ATG (U is treated as T) until a stop codon; return the one-letter protein string.

    Returns '' if there is no ATG; an incomplete trailing codon is ignored; unknown codons give 'X'."""
    dna = mrna.upper().replace("U", "T")
    start = dna.find("ATG")
    if start == -1:
        return ""
    out = []
    for i in range(start, len(dna) - 2, 3):
        aa = CODON_TABLE.get(dna[i:i + 3], "X")
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def classify(orig: str, mut: str) -> str:
    """Classify a mutation as 'Silent', 'Missense', 'Nonsense' or 'Frameshift'.

    A length change that is not a multiple of 3 is a Frameshift; otherwise the translated proteins are compared."""
    orig_u, mut_u = orig.upper(), mut.upper()
    po, pm = translate(orig_u), translate(mut_u)
    if len(orig_u) != len(mut_u) and (len(mut_u) - len(orig_u)) % 3 != 0:
        return "Frameshift"
    if po == pm:
        return "Silent"
    if len(pm) < len(po) and po.startswith(pm):
        return "Nonsense"
    return "Missense"


def pcr_copies(cycles: int, efficiency: float = 1.0) -> float:
    """Return (1 + efficiency) ** cycles, the expected number of copies per template. Raises ValueError if cycles < 0."""
    if cycles < 0:
        raise ValueError("cycles must be non-negative")
    return float((1.0 + efficiency) ** cycles)


def cycles_needed(target: float, efficiency: float = 1.0) -> int:
    """Return the smallest number of PCR cycles producing at least `target` copies (0 if target <= 1).

    Raises ValueError if efficiency <= 0 and target > 1."""
    if target <= 1:
        return 0
    if efficiency <= 0:
        raise ValueError("efficiency must be positive when target > 1")
    n = 0
    while pcr_copies(n, efficiency) < target:
        n += 1
    return n


def digest(seq: str, site: str, cut_offset: int = 1) -> list[str]:
    """Cut seq at every occurrence of site and return the fragments in order.

    cut_offset is the 0-based cut position inside the site (EcoRI G^AATTC = 1). No site gives [seq]; an empty seq gives []."""
    s = seq.upper()
    pat = site.upper()
    if not s:
        return []
    if not pat:
        return [s]

    cuts: list[int] = []
    start = s.find(pat)
    while start != -1:
        cut_pos = max(0, min(len(s), start + cut_offset))
        cuts.append(cut_pos)
        start = s.find(pat, start + 1)

    pieces: list[str] = []
    prev = 0
    for c in cuts + [len(s)]:
        pieces.append(s[prev:c])
        prev = c
    return pieces


def copy_sequential(s: str, n: int) -> tuple[list[str], int]:
    """Make 2**n copies one by one. Returns (list of copies, number of copy operations = 2**n). Raises ValueError if n < 0."""
    if n < 0:
        raise ValueError("n must be non-negative")
    count = 2 ** n
    return [s for _ in range(count)], count


def copy_doubling(s: str, n: int) -> tuple[list[str], int]:
    """Make 2**n copies by doubling the pool each round. Returns (list of copies, number of rounds = n). Raises ValueError if n < 0."""
    if n < 0:
        raise ValueError("n must be non-negative")
    pool = [s]
    for _ in range(n):
        pool = pool + pool
    return pool, n