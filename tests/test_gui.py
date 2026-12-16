"""Tests for the GUI helpers and drawing actions (no display needed: a fake canvas records calls)."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from biotoolkit import biotoolkit_gui as gui  # noqa: E402


class FakeCanvas:
    """Records every create_* call so tests can count what was drawn."""

    def __init__(self):
        self.calls = []

    def __getattr__(self, name):
        return lambda *args, **kwargs: self.calls.append((name, args, kwargs))

    def count(self, kind):
        return sum(1 for name, _, _ in self.calls if name == kind)


class GuiHelpers(unittest.TestCase):
    def test_cli_text(self):
        self.assertIn("Sites (1-based): 5", gui.run_cli("digest", "ACGTGAATTCACGT", "--enzyme", "GAATTC"))

    def test_cli_error_becomes_value_error(self):
        with self.assertRaises(ValueError):
            gui.run_cli("reversals", "1", "1")  # not a permutation

    def test_repl_transcript(self):
        self.assertIn("biotoolkit> gc_content(s)\n1.0", gui.repl("set s = 'GGCC'", "gc_content(s)"))


class GuiActions(unittest.TestCase):
    def test_restriction_map_matches_cli_and_draws_fragments(self):
        c = FakeCanvas()
        text = gui.restriction_map({"seq": "ACGTGAATTCACGT", "site": "gaattc", "offset": "1"}, c)
        self.assertEqual(text, gui.run_cli("digest", "ACGTGAATTCACGT", "--enzyme", "GAATTC", "--cut-offset", "1"))
        self.assertEqual(c.count("create_rectangle"), 2)  # fragments of 5 and 9 bp
        self.assertEqual(c.count("create_line"), 1)  # one cut

    def test_restriction_map_zero_sites(self):
        c = FakeCanvas()
        gui.restriction_map({"seq": "AAAA", "site": "GAATTC", "offset": "1"}, c)
        self.assertEqual(c.count("create_rectangle"), 1)
        self.assertEqual(c.count("create_line"), 0)

    def test_restriction_map_cut_offset_is_used(self):
        text = gui.restriction_map({"seq": "ACGGCCTT", "site": "GGCC", "offset": "2"}, FakeCanvas())
        self.assertIn("length 4", text)  # GG^CC splits 8 bp into 4 + 4

    def test_gc_plot_text_and_errors(self):
        text = gui.gc_plot({"seq": "ggccAATT", "window": "4"}, FakeCanvas())
        self.assertIn("biotoolkit> gc_content(seq)\n0.5", text)
        self.assertIn("(0, 'GGCC', 1.0)", text)
        for bad in ({"seq": "", "window": "4"}, {"seq": "ACGN", "window": "2"},
                    {"seq": "ACGT", "window": "0"}, {"seq": "ACGT", "window": "x"}):
            with self.assertRaises(ValueError):
                gui.gc_plot(bad, FakeCanvas())

    def test_gc_plot_window_longer_than_sequence(self):
        gui.gc_plot({"seq": "ACGT", "window": "500"}, FakeCanvas())  # clamped, must not crash

    def test_motif_logo_matches_cli(self):
        seqs = "ATGCGTACGTTAGCATC TTAGCATCGGATCCGAT GGATCGATCCGATTACG"
        text = gui.motif_logo({"seqs": seqs, "length": "4"}, FakeCanvas())
        self.assertTrue(text.startswith("Greedy: motifs=TTAG TTAG TTAC consensus=TTAG score=11"))
        with self.assertRaises(ValueError):
            gui.motif_logo({"seqs": "ATGC", "length": "4"}, FakeCanvas())  # needs two sequences
        with self.assertRaises(ValueError):
            gui.motif_logo({"seqs": "ACGTACGTACGTACGT ACGTACGTACGTACGT", "length": "13"}, FakeCanvas())

    def test_permutation_matches_cli(self):
        c = FakeCanvas()
        text = gui.permutation({"perm": "6 1 2 3 4 5"}, c)
        self.assertEqual(text, gui.run_cli("reversals", "6", "1", "2", "3", "4", "5"))
        self.assertIn("Exact reversal distance (BFS): 2", text)
        self.assertEqual(c.count("create_rectangle"), 6 * 6)  # start + 5 reversal rows, 6 cells each

    def test_permutation_errors(self):
        for bad in ("", "1 1", "a b", " ".join(map(str, range(13, 0, -1)))):
            with self.assertRaises(ValueError):
                gui.permutation({"perm": bad}, FakeCanvas())


if __name__ == "__main__":
    unittest.main()
