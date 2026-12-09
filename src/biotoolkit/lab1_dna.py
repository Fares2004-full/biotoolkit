"""Lab 1: DNA basics.

Indexing: find_sites returns 1-based positions. Other functions take no positions.
parse_fasta, most_gc_rich_window and storage_mb are NOT in the supplied lab files
and are unimplemented stubs.
"""

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def complement(seq: str) -> str:
    result = ""
    for c in seq:
        result += COMPLEMENT[c]
    return result


def reverse_complement(seq: str) -> str:
    return complement(seq)[::-1]


def gc_content(seq: str) -> float:
    count = 0
    for c in seq:
        if c in "CG":
            count += 1
    return count / len(seq)


def hydrogen_bonds(seq: str) -> int:
    count = 0
    for c in seq:
        if c in "AT":
            count += 2
        else:
            count += 3
    return count


def is_palindromic_site(seq: str) -> bool:
    return seq == reverse_complement(seq)


def find_sites(seq: str, site: str) -> list[int]:
    """1-based start positions of every (overlapping) occurrence of site in seq."""
    positions = []
    for i in range(len(seq)):
        j = 0
        while j < len(site) and i + j < len(seq) and site[j] == seq[i + j]:
            j += 1
        if j == len(site):
            positions.append(i + 1)
    return positions


def most_gc_rich_window(seq: str, window: int):
    """TODO: return (zero-based start index, window string, GC fraction). Not in supplied labs."""
    raise NotImplementedError("lab1_dna.most_gc_rich_window is not implemented")


def parse_fasta(text: str) -> dict:
    """TODO: return {record name: sequence}. Not in supplied labs."""
    raise NotImplementedError("lab1_dna.parse_fasta is not implemented")


def storage_mb(*args, **kwargs):
    """TODO: signature unknown (not in supplied labs)."""
    raise NotImplementedError("lab1_dna.storage_mb is not implemented")
