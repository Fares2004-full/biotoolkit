"""TODO (tests owner) — unittest tests for Labs 1-7 (unittest ONLY, not pytest).

For every lab: at least one normal case and the edge cases below.
  Lab 1: complement/reverse_complement, gc_content (empty seq, lowercase, non-ACGT),
         hydrogen_bonds, find_sites is 1-BASED, parse_fasta multi-line, most_gc_rich_window
  Lab 2: translate with incomplete trailing codon, classify cases, digest with zero cuts,
         pcr_copies / cycles_needed
  Lab 3/4: delta_multiset preserves duplicates (Counter), empty multiset, brute force == backtracking,
           mirror is also a solution
  Lab 5/6: profile/consensus/score, motif length > shortest sequence, hamming, B&B == brute force median
  Lab 7: reverse (1-based inclusive), permutation of length 1, bfs_distances vs simple_reversal_sort
         (approximation ratio), pancake_sort result is sorted
Run:  python -m unittest discover -s tests -v
"""


import unittest

from biotoolkit import lab1_dna, lab2_ops


class TestLab1DNA(unittest.TestCase):
    def test_standard_vectors(self):
        self.assertEqual(lab1_dna.complement("ATGCGTTAGC"), "TACGCAATCG")
        self.assertEqual(lab1_dna.reverse_complement("ATGCGTTAGC"), "GCTAACGCAT")
        self.assertAlmostEqual(lab1_dna.gc_content("ATGCGTTAGC"), 0.5, places=3)
        self.assertEqual(lab1_dna.hydrogen_bonds("ATCG"), 10)
        self.assertTrue(lab1_dna.is_palindromic_site("GAATTC"))
        self.assertFalse(lab1_dna.is_palindromic_site("ATGCGTTAGC"))

    def test_find_sites_one_based_and_overlapping(self):
        self.assertEqual(lab1_dna.find_sites("AAAA", "AA"), [1, 2, 3])
        self.assertEqual(lab1_dna.find_sites("a" * 17 + "gaattc", "GAATTC"), [18])
        self.assertEqual(lab1_dna.find_sites("ATGC", "GAATTC"), [])
        self.assertEqual(lab1_dna.find_sites("ATGC", ""), [])

    def test_parse_fasta_multiline_and_gc(self):
        # seq1: 58 bp, 30 GC -> 30/58 = 0.51724 ; seq2: 26 bp, 2 GC -> 2/26 = 0.0769
        fasta = (
            ">seq1 sample description\n"
            + "gc" * 10 + "\n"
            + "GC" * 5 + "at" * 14 + "\n"
            + ">seq2\n"
            + "gc" + "at" * 12 + "\n"
        )
        records = lab1_dna.parse_fasta(fasta)
        self.assertEqual(list(records.keys()), ["seq1", "seq2"])
        self.assertEqual(len(records["seq1"]), 58)
        self.assertAlmostEqual(lab1_dna.gc_content(records["seq1"]), 30 / 58, places=6)
        self.assertAlmostEqual(lab1_dna.gc_content(records["seq1"]), 0.517, places=3)
        self.assertEqual(len(records["seq2"]), 26)
        self.assertAlmostEqual(lab1_dna.gc_content(records["seq2"]), 0.077, places=3)

    def test_most_gc_rich_window_and_storage(self):
        idx, win, gc = lab1_dna.most_gc_rich_window("AAATTTGCGCAAAT", 4)
        self.assertEqual(idx, 6)
        self.assertEqual(win, "GCGC")
        self.assertAlmostEqual(gc, 1.0, places=3)
        self.assertEqual(lab1_dna.most_gc_rich_window("", 5), (0, "", 0.0))
        self.assertEqual(lab1_dna.most_gc_rich_window("GC", 10), (0, "GC", 1.0))
        self.assertAlmostEqual(lab1_dna.storage_mb(4_000_000), 1.0, places=6)
    
    def test_edge_cases(self):
        self.assertEqual(lab1_dna.gc_content(""), 0.0)
        self.assertEqual(lab1_dna.complement("atgcn"), "TACGN")
        self.assertEqual(lab1_dna.hydrogen_bonds("ATN"), 4)
        self.assertFalse(lab1_dna.is_palindromic_site(""))
        self.assertFalse(lab1_dna.is_palindromic_site("NN"))


class TestLab2Ops(unittest.TestCase):
    def test_transcribe_and_translate(self):
        self.assertEqual(lab2_ops.transcribe("atgc"), "AUGC")
        self.assertEqual(lab2_ops.translate("AUGGCUUUGGGGUAA"), "MALG")
        self.assertEqual(lab2_ops.translate("AUGGCUUGGGGGUAA"), "MAWG")

    def test_translate_edge_cases(self):
        self.assertEqual(lab2_ops.translate("GGGGGG"), "")         # No AUG
        self.assertEqual(lab2_ops.translate("auggcuug"), "MA")     # Lowercase + incomplete trailing codon
        self.assertEqual(lab2_ops.translate("AUGNNNUAA"), "MX")    # Non-ACGT codon

    def test_classify(self):
        self.assertEqual(lab2_ops.classify("ATGGCTTAA", "ATGGCCTAA"), "Silent")
        self.assertEqual(lab2_ops.classify("ATGGCTTAA", "ATGGGTTAA"), "Missense")
        self.assertEqual(lab2_ops.classify("ATGTGGGCCTAA", "ATGTAGGCCTAA"), "Nonsense")
        self.assertEqual(lab2_ops.classify("ATGGCTTAA", "ATGGCTTA"), "Frameshift")

    def test_pcr(self):
        self.assertAlmostEqual(lab2_ops.pcr_copies(30, 1.0), 1073741824.0, places=3)
        self.assertEqual(lab2_ops.cycles_needed(8, 1.0), 3)
        self.assertEqual(lab2_ops.cycles_needed(1, 0.0), 0)
        with self.assertRaises(ValueError):
            lab2_ops.cycles_needed(10, 0.0)

    def test_digest_and_zero_cut(self):
        frags = lab2_ops.digest("TTGAATTCAGGGGAATTCCCT", "GAATTC", 1)
        self.assertEqual([len(f) for f in frags], [3, 10, 8])
        # Zero-cut enzyme and lowercase
        self.assertEqual(lab2_ops.digest("atgcgt", "GAATTC", 1), ["ATGCGT"])
        self.assertEqual(lab2_ops.digest("", "GAATTC", 1), [])

    def test_copy_helpers(self):
        seq_res, seq_ops = lab2_ops.copy_sequential("ACGT", 3)
        dbl_res, dbl_ops = lab2_ops.copy_doubling("ACGT", 3)
        self.assertEqual(len(seq_res), 8)
        self.assertEqual(seq_ops, 8)
        self.assertEqual(len(dbl_res), 8)
        self.assertEqual(dbl_ops, 3)