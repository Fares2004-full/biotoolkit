import sys
import unittest
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from biotoolkit import (
    lab1_dna,
    lab2_ops,
    lab3_pdp_brute,
    lab4_pdp_bb,
    lab5_motif_score,
    lab6_motif_search,
    lab7_rearrangements,
)


class TestLab1DNA(unittest.TestCase):
    def test_complement(self):
        self.assertEqual(lab1_dna.complement("ATGCGTTAGC"), "TACGCAATCG")
        self.assertEqual(lab1_dna.reverse_complement("ATGCGTTAGC"), "GCTAACGCAT")
        self.assertEqual(lab1_dna.complement("atgcn"), "TACGN")

    def test_gc_content(self):
        self.assertAlmostEqual(lab1_dna.gc_content("ATGCGTTAGC"), 0.5, places=3)
        self.assertEqual(lab1_dna.gc_content(""), 0.0)

    def test_find_sites(self):
        self.assertEqual(lab1_dna.find_sites("AAAA", "AA"), [1, 2, 3])
        self.assertEqual(lab1_dna.find_sites("a" * 17 + "gaattc", "GAATTC"), [18])
        self.assertEqual(lab1_dna.find_sites("ATGC", "GAATTC"), [])
        self.assertEqual(lab1_dna.find_sites("", "GAATTC"), [])

    def test_parse_fasta(self):
        fasta = (
            ">seq1\n"
            + "gc" * 15 + "\n"
            + "at" * 14 + "\n"
            + ">seq2\n"
            + "gc" + "at" * 12 + "\n"
        )
        records = lab1_dna.parse_fasta(fasta)
        self.assertEqual(len(records["seq1"]), 58)
        self.assertAlmostEqual(lab1_dna.gc_content(records["seq1"]), 0.517, places=3)
        self.assertEqual(len(records["seq2"]), 26)
        self.assertAlmostEqual(lab1_dna.gc_content(records["seq2"]), 0.077, places=3)


class TestLab2Ops(unittest.TestCase):
    def test_translate(self):
        self.assertEqual(lab2_ops.translate("AUGGCUUUGGGGUAA"), "MALG")
        self.assertEqual(lab2_ops.translate("AUGGCUUGGGGGUAA"), "MAWG")

    def test_translate_edges(self):
        self.assertEqual(lab2_ops.translate("GGGGGG"), "")
        self.assertEqual(lab2_ops.translate("auggcuug"), "MA")
        self.assertEqual(lab2_ops.translate("AUGNNNUAA"), "MX")

    def test_pcr_copies(self):
        self.assertAlmostEqual(lab2_ops.pcr_copies(30, 1.0), 1073741824.0, places=3)

    def test_digest(self):
        frags = lab2_ops.digest("TTGAATTCAGGGGAATTCCCT", "GAATTC", 1)
        self.assertEqual([len(f) for f in frags], [3, 10, 8])
        self.assertEqual(lab2_ops.digest("atgcgt", "GAATTC", 1), ["ATGCGT"])
        self.assertEqual(lab2_ops.digest("", "GAATTC", 1), [])



class TestLab3PDPBrute(unittest.TestCase):
    def test_brute_force_pdp(self):
        L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
        self.assertEqual(
            lab3_pdp_brute.brute_force_pdp(L),
            [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]],
        )

    def test_pdp_edges(self):
        self.assertEqual(lab3_pdp_brute.brute_force_pdp([]), [])
        self.assertEqual(lab3_pdp_brute.brute_force_pdp([1, 2]), [])


class TestLab4PDPBB(unittest.TestCase):
    def test_partial_digest(self):
        L = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
        sols, stats = lab4_pdp_bb.partial_digest(L)
        self.assertEqual(sols, [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]])
        self.assertEqual(stats["calls"], 7)
        self.assertEqual(stats["tested"], 10)

    def test_partial_digest_empty(self):
        sols, stats = lab4_pdp_bb.partial_digest([])
        self.assertEqual(sols, [])
        self.assertEqual(stats, {"calls": 0, "tested": 0})


class TestLab5MotifScore(unittest.TestCase):
    def test_consensus_and_score(self):
        sites = ["ACGTACGT", "ACGTACGT", "ACGTACGT", "ACGTCCAT"]
        self.assertEqual(lab5_motif_score.consensus(sites), "ACGTACGT")
        self.assertEqual(lab5_motif_score.score(sites), 30)

    def test_consensus_score(self):
        dna = ["AAACGTAAA", "TTACGTTTT", "GGACGTGGG"]
        self.assertEqual(lab5_motif_score.consensus_score(dna, [3, 3, 3], 4), 12)

    def test_motif_edges(self):
        self.assertEqual(lab5_motif_score.greedy_motif_search(["AC", "ACGT"], 5), [])
        self.assertEqual(lab5_motif_score.brute_force_motif(["AC", "ACGT"], 5), (None, 0))


class TestLab6MotifSearch(unittest.TestCase):
    def test_median_string_bb(self):
        dna = ["ACGT", "ACGT", "ACGT"]
        self.assertEqual(
            lab6_motif_search.median_string_bb(dna, 4),
            ("ACGT", 0, 29, 4),
        )


class TestLab7Rearrangements(unittest.TestCase):
    def test_simple_reversal_sort(self):
        steps = lab7_rearrangements.simple_reversal_sort((6, 1, 2, 3, 4, 5))
        self.assertEqual(len(steps), 5)
        self.assertEqual([m for m, _ in steps], [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6)])
        self.assertEqual(steps[-1][1], (1, 2, 3, 4, 5, 6))

    def test_bfs_distances(self):
        dist = lab7_rearrangements.bfs_distances(6)
        self.assertEqual(dist[(6, 1, 2, 3, 4, 5)], 2)
        self.assertEqual(max(dist.values()), 5)

    def test_pancake_and_len1(self):
        self.assertEqual(lab7_rearrangements.pancake_sort((3, 1, 4, 2)), [3, 4, 2, 3])
        self.assertEqual(lab7_rearrangements.simple_reversal_sort((1,)), [])
        self.assertEqual(lab7_rearrangements.pancake_sort((1,)), [])
        self.assertEqual(lab7_rearrangements.bfs_distances(1), {(1,): 0})



if __name__ == "__main__":
    unittest.main()