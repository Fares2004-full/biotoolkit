"""Extra unit tests: functions and edge cases not covered by test_labs.py (values from the lab manual)."""

import sys
import unittest
from collections import Counter
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from biotoolkit import (  # noqa: E402
    lab1_dna as l1, lab2_ops as l2, lab3_pdp_brute as l3, lab4_pdp_bb as l4,
    lab5_motif_score as l5, lab6_motif_search as l6, lab7_rearrangements as l7,
)

SEQ = "ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT"
DNA6 = ["ACGTTTGACCGA", "TTACGTAGGCAT", "GGACGTCTATTC", "CCATACGTAGGA"]
SMALL5 = ["GGCACGTCAATA", "CGGTTCAATGCC", "CTACTGCATGCT", "CTTGTGGTTCAT"]


class Lab1Extra(unittest.TestCase):
    def test_hydrogen_bonds(self):
        self.assertEqual(l1.hydrogen_bonds("GATTACA"), 16)
        self.assertEqual(l1.hydrogen_bonds(""), 0)

    def test_palindromic_site(self):
        self.assertTrue(l1.is_palindromic_site("GAATTC"))
        self.assertTrue(l1.is_palindromic_site("GGCC"))
        self.assertFalse(l1.is_palindromic_site("GAATTG"))
        self.assertFalse(l1.is_palindromic_site("GAATNC"))
        self.assertFalse(l1.is_palindromic_site(""))

    def test_most_gc_rich_window_is_zero_based(self):
        self.assertEqual(l1.most_gc_rich_window(SEQ, 20), (17, "GAATTCAAGCTTGGGGCCCG", 0.6))
        self.assertEqual(l1.most_gc_rich_window("ATGC", 10), (0, "ATGC", 0.5))
        self.assertEqual(l1.most_gc_rich_window("", 5), (0, "", 0.0))

    def test_find_sites_is_one_based_and_overlapping(self):
        self.assertEqual(l1.find_sites(SEQ, "GAATTC"), [18])
        self.assertEqual(l1.find_sites(SEQ, "GGCC"), [11, 32])
        self.assertEqual(l1.find_sites("AAAA", "AA"), [1, 2, 3])
        self.assertEqual(l1.find_sites("aagaattcaa", "gaattc"), [3])

    def test_storage_and_fasta_errors(self):
        self.assertEqual(l1.storage_mb(3_100_000_000), 775.0)
        self.assertEqual(l1.storage_mb(0), 0.0)
        for bad in ("ACGT", ">a\nAC\n>a\nGT\n", ">\nACGT"):
            with self.assertRaises(ValueError):
                l1.parse_fasta(bad)
        self.assertEqual(l1.parse_fasta(">a x\nac\ngt\n"), {"a": "ACGT"})


class Lab2Extra(unittest.TestCase):
    def test_transcribe_and_translate(self):
        self.assertEqual(l2.transcribe("atgc"), "AUGC")
        self.assertEqual(l2.translate("GGAUGGCUUGGGGCUAA"), "MAWG")
        self.assertEqual(l2.translate("GGGCCC"), "")
        self.assertEqual(l2.translate("AUGGCUUG"), "MA")
        self.assertEqual(l2.translate("AUGNNNUAA"), "MX")

    def test_classify(self):
        o = "AUGGCUUGGGGCUAA"
        self.assertEqual(l2.classify(o, "AUGGCCUGGGGCUAA"), "Silent")
        self.assertEqual(l2.classify(o, "AUGGAUUGGGGCUAA"), "Missense")
        self.assertEqual(l2.classify(o, "AUGGCUUGAGGCUAA"), "Nonsense")
        self.assertEqual(l2.classify(o, "AUGAGCUUGGGGCUAA"), "Frameshift")
        self.assertEqual(l2.classify(o, o), "Silent")

    def test_pcr(self):
        self.assertEqual(l2.pcr_copies(30), 1073741824.0)
        self.assertEqual(l2.cycles_needed(1_000_000), 20)
        self.assertEqual(l2.cycles_needed(1_000_000_000, 0.9), 33)
        self.assertEqual(l2.cycles_needed(1), 0)
        with self.assertRaises(ValueError):
            l2.pcr_copies(-1)
        with self.assertRaises(ValueError):
            l2.cycles_needed(100, 0)

    def test_digest_cases(self):
        self.assertEqual([len(x) for x in l2.digest("AAGAATTCTTGAATTCGG", "GAATTC", 1)], [3, 8, 7])
        self.assertEqual(l2.digest("ATGC", "GAATTC"), ["ATGC"])
        self.assertEqual(l2.digest("", "GAATTC"), [])

    def test_copy_strategies(self):
        pool, ops = l2.copy_sequential("ACGT", 3)
        self.assertEqual((len(pool), ops), (8, 8))
        pool, rounds = l2.copy_doubling("ACGT", 3)
        self.assertEqual((len(pool), rounds), (8, 3))
        with self.assertRaises(ValueError):
            l2.copy_doubling("A", -1)


class PdpExtra(unittest.TestCase):
    def test_delta_and_n(self):
        self.assertEqual(sorted(l3.delta_multiset([0, 3, 5, 9]).elements()), [2, 3, 4, 5, 6, 9])
        self.assertEqual(l3.delta_multiset([]), Counter())
        self.assertEqual((l3.n_from_len(10), l3.n_from_len(5)), (5, None))

    def test_mirror_and_homometric(self):
        self.assertEqual(l3.mirror([0, 3, 6, 8, 10]), [0, 2, 4, 7, 10])
        self.assertEqual(l3.mirror([]), [])
        a, b = [0, 1, 4, 10, 12, 17], [0, 1, 8, 11, 13, 17]
        self.assertEqual(l3.delta_multiset(a), l3.delta_multiset(b))
        self.assertNotEqual(l3.mirror(a), b)
        self.assertEqual(len(l3.brute_force_pdp(sorted(l3.delta_multiset(a).elements()))), 4)

    def test_distances_and_search_stats(self):
        self.assertEqual(l4.distances(5, [0, 2, 7, 10]), Counter({5: 2, 3: 1, 2: 1}))
        sols, stats = l4.partial_digest(sorted(l3.delta_multiset([0, 1, 4, 10, 12, 17]).elements()))
        self.assertEqual((len(sols), stats["calls"], stats["tested"]), (4, 17, 26))
        self.assertEqual(l4.partial_digest([]), ([], {"calls": 0, "tested": 0}))

    def test_spdp(self):
        self.assertEqual(l4.spdp([2, 4, 5, 9, 10, 12], [2, 2, 5, 5]),
                         (14, [(2, 12), (4, 10), (5, 9)], [[0, 2, 4, 9, 14], [0, 5, 10, 12, 14]]))
        self.assertEqual(l4.spdp([], [1]), (0, [], []))


class MotifExtra(unittest.TestCase):
    def test_profile_info_windows(self):
        self.assertEqual(l5.profile(["ACGT", "ACCT", "TCGT", "ACGA"]),
                         {"A": [3, 0, 0, 1], "C": [0, 4, 1, 0], "G": [0, 0, 3, 0], "T": [1, 0, 0, 3]})
        self.assertAlmostEqual(l5.info_content([3, 1, 1, 0]), 0.629, places=3)
        self.assertEqual(l5.info_content([5, 5, 5, 5]), 0.0)
        self.assertEqual(l5.info_content([0, 0, 0, 0]), 0.0)
        self.assertEqual(l5.windows("ACGTAC", 4), ["ACGT", "CGTA", "GTAC"])
        self.assertEqual(l5.windows("AC", 5), [])

    def test_greedy_vs_brute_force(self):
        g = l5.greedy_motif_search(SMALL5, 4)
        self.assertEqual((g, l5.score(g)), (["TCAA", "TCAA", "TGCA", "TCAT"], 13))
        self.assertEqual(l5.brute_force_motif(SMALL5, 4), ((6, 4, 5, 8), 14))

    def test_hamming_and_distances(self):
        self.assertEqual((l6.hamming("AAAAAA", "ACAAAC"), l6.hamming("ACGTAC", "AGGTCC")), (2, 2))
        self.assertEqual(l6.total_distance("AC", ["GGACTT", "TTCAGG"]), 1)
        self.assertEqual(l6.brute_force_median(DNA6, 4), ("ACGT", 0))
        self.assertEqual(l6.brute_force_median([], 4), ("", 0))
        self.assertEqual(l6.nearest_windows("ACGT", DNA6), [1, 3, 3, 5])
        self.assertEqual(l6.nearest_windows("A", ["CAA"]), [2])  # leftmost window wins ties

    def test_median_string_equivalence_and_limits(self):
        self.assertEqual(l6.median_string_bb(DNA6, 4), ("ACGT", 0, 33, 4))
        self.assertEqual(l6.median_string_bb(["AC", "ACGT"], 5), ("", 0, 0, 0))
        best = l5.brute_force_motif(SMALL5, 4)[1]
        self.assertEqual(best, len(SMALL5) * 4 - l6.median_string_bb(SMALL5, 4)[1])


class RearrangementExtra(unittest.TestCase):
    def test_reverse_is_one_based_and_pure(self):
        p = (1, 2, 3, 4, 5, 6, 7, 8)
        self.assertEqual(l7.reverse(p, 3, 5), (1, 2, 5, 4, 3, 6, 7, 8))
        self.assertEqual(p, (1, 2, 3, 4, 5, 6, 7, 8))
        self.assertEqual(l7.reverse((1,), 1, 1), (1,))

    def test_simple_sort_and_bfs(self):
        self.assertEqual(len(l7.simple_reversal_sort((6, 1, 2, 3, 4, 5))), 5)
        self.assertEqual([m for m, _ in l7.simple_reversal_sort((2, 3, 4, 5, 1))], [(1, 5), (2, 5)])
        self.assertEqual(l7.simple_reversal_sort((1,)), [])
        d = l7.bfs_distances(6)
        self.assertEqual((len(d), max(d.values()), d[(6, 1, 2, 3, 4, 5)]), (720, 5, 2))
        self.assertEqual(dict(Counter(l7.bfs_distances(4).values())), {0: 1, 1: 6, 2: 15, 3: 2})
        self.assertEqual(l7.bfs_distances(1), {(1,): 0})

    def test_pancake(self):
        self.assertEqual(l7.pancake_sort((3, 1, 4, 2)), [3, 4, 2, 3])
        self.assertEqual(l7.pancake_sort((1,)), [])
        self.assertEqual([max(l7.bfs_distances(n, True).values()) for n in range(1, 6)], [0, 1, 3, 4, 5])


if __name__ == "__main__":
    unittest.main()
