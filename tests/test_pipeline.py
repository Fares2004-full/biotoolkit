"""Tests for the pipeline, REPL and CLI (stdlib unittest only)."""

import io
import os
import re
import sys
import tempfile
import unittest
from unittest import mock
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from biotoolkit import cli, pipeline  # noqa: E402
from biotoolkit.repl import REGISTRY, Repl  # noqa: E402

EXAMPLE = (ROOT / "data" / "example.fasta").read_text(encoding="utf-8")
# Small input keeps most tests fast (the real example makes the brute-force motif stage take seconds).
SMALL = (">s1\nATGCGTACGAATTCGGATCCTTAGCGAATTCAAGG\n>s2\nTTAGCATCGGATCCGATCGAATTCGGCTAGC\n"
         ">s3\nGGATCGATCCGATTACGAATTCCATGCATGC\n")
SECTIONS = ["[1] FASTA summary", "[2] Restriction sites", "[3] Digest fragments",
            "[4] Partial digest reconstruction", "[5] Motif analysis", "[6] Rearrangement demo"]


def run(*args):
    """Run the CLI in-process; return (exit code, stdout, stderr)."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        try:
            code = cli.main(list(args))
        except SystemExit as exc:
            code = exc.code
    return code or 0, out.getvalue(), err.getvalue()


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self._cwd = os.getcwd()
        os.chdir(ROOT)  # the pipeline reads data/ from the working directory

    def tearDown(self):
        os.chdir(self._cwd)

    def test_six_sections_in_fixed_order(self):
        text = pipeline.run_pipeline(SMALL, "GAATTC", input_label="example.fasta")
        positions = [text.index(s) for s in SECTIONS]
        self.assertEqual(positions, sorted(positions))
        self.assertTrue(text.rstrip().endswith("end of report"))

    def test_deterministic_and_portable(self):
        a = pipeline.run_pipeline(SMALL, "GAATTC", input_label="example.fasta")
        b = pipeline.run_pipeline(SMALL, "GAATTC", input_label="example.fasta")
        self.assertEqual(a, b)
        self.assertNotIn(str(ROOT), a)
        self.assertIsNone(re.search(r"\d{4}-\d{2}-\d{2}|\d{2}:\d{2}:\d{2}|/home/|[A-Z]:\\", a))

    def test_known_values_for_example(self):
        text = pipeline.run_pipeline(EXAMPLE, "GAATTC")
        self.assertIn("positions: [15, 40]", text)
        self.assertIn("lengths: [15, 25, 67]", text)
        self.assertIn("reconstructed: yes", text)
        self.assertIn("equivalence (score = t*l - distance): yes", text)

    def test_zero_cuts_does_not_crash(self):
        text = pipeline.run_pipeline(SMALL, "CCCCCCCCCC")
        self.assertIn("positions: []", text)
        self.assertIn("skipped: zero cut sites", text)
        self.assertIn("end of report", text)

    def test_empty_enzyme_and_empty_fasta(self):
        self.assertIn("skipped: empty enzyme site", pipeline.run_pipeline(SMALL, ""))
        with mock.patch.object(pipeline, "MAX_BF_MOTIF_VECTORS", 10):  # skip slow brute force
            text = pipeline.run_pipeline("", "GAATTC")
        self.assertIn("(no records found)", text)
        self.assertIn("end of report", text)

    def test_single_record_falls_back_to_motif_file(self):
        with mock.patch.object(pipeline, "MAX_BF_MOTIF_VECTORS", 10):  # skip slow brute force
            text = pipeline.run_pipeline(">only\nATGCGTACGAATTCGGATCCTTAGC\n", "GAATTC")
        self.assertIn("source: data/motif_example.txt", text)

    def test_permutation_overrides_data_file(self):
        default = pipeline.run_pipeline(SMALL, "GAATTC")
        self.assertIn("source: data/permutation.txt", default)
        text = pipeline.run_pipeline(SMALL, "GAATTC", permutation=(6, 1, 2, 3, 4, 5))
        self.assertIn("permutation: (6, 1, 2, 3, 4, 5)", text)
        self.assertIn("approximation ratio: 5 / 2 = 2.5", text)

    def test_motif_length_longer_than_shortest_sequence(self):
        text = pipeline.run_pipeline(">a\nGAATTCAAGG\n>b\nTTGAATTCAA\n", "GAATTC", motif_len=50)
        self.assertIn("skipped: motif_len 50 exceeds shortest sequence", text)

    def test_window_longer_than_sequence(self):
        self.assertIn("skipped (sequence shorter than window)",
                      pipeline.run_pipeline(SMALL, "GAATTC", window=1000))

    def test_lowercase_input_matches_uppercase(self):
        up = pipeline.run_pipeline(SMALL, "GAATTC", input_label="x")
        low = pipeline.run_pipeline(SMALL.lower().replace(">seq", ">seq"), "gaattc", input_label="x")
        self.assertEqual(up.split("[1]", 1)[1], low.split("[1]", 1)[1])

    def test_long_median_motif_is_skipped_not_run(self):
        text = pipeline.run_pipeline(SMALL, "GAATTC", motif_len=9)
        self.assertIn("median string: skipped", text)


class ReplTests(unittest.TestCase):
    def setUp(self):
        self.repl = Repl()

    def test_set_ls_and_reuse(self):
        self.repl.execute('set x = "ATGC"')
        self.assertIn("x = 'ATGC'", self.repl.execute("ls"))
        self.assertEqual(self.repl.execute("reverse_complement(x)"), "'GCAT'")

    def test_assignment_without_set(self):
        self.repl.execute("n = 5")
        self.assertEqual(self.repl.execute("n"), "5")

    def test_help_shows_signature_and_docs(self):
        text = self.repl.execute("help find_sites")
        self.assertIn("find_sites(", text)
        self.assertIn("1-based", text)
        self.assertIn("complement", self.repl.execute("help"))

    def test_every_registered_function_is_documented(self):
        import inspect
        missing = [n for n, f in REGISTRY.items() if not inspect.getdoc(f)]
        self.assertEqual(missing, [])

    def test_unsafe_input_is_rejected(self):
        for bad in ("import os", '__import__("os")', 'open("x")', 'eval("1")', 'exec("x=1")',
                    "x.upper()", "1 + 1", "lambda: 1", "unknown_name(1)"):
            self.assertTrue(self.repl.execute(bad).startswith("Error"), bad)

    def test_unknown_help_and_bad_set(self):
        self.assertTrue(self.repl.execute("help nope").startswith("Error"))
        self.assertTrue(self.repl.execute("set help = 1").startswith("Error"))
        self.assertTrue(self.repl.execute("set 1bad = 1").startswith("Error"))

    def test_pipeline_available_in_repl(self):
        cwd = os.getcwd()
        os.chdir(ROOT)
        try:
            text = self.repl.execute('pipeline(">s1\\nATGCGAATTCATGC\\n>s2\\nTTGAATTCAA\\n", "GAATTC")')
        finally:
            os.chdir(cwd)
        self.assertIn("[6] Rearrangement demo", text)


class CliTests(unittest.TestCase):
    def setUp(self):
        self._cwd = os.getcwd()
        os.chdir(ROOT)

    def tearDown(self):
        os.chdir(self._cwd)

    def test_mutate_uses_classify(self):
        o = "ATGGCTTGGGGCTAA"
        for mut, expected in (("ATGGCCTGGGGCTAA", "Silent"), ("ATGGATTGGGGCTAA", "Missense"),
                              ("ATGGCTTGAGGCTAA", "Nonsense"), ("ATGAGCTTGGGGCTAA", "Frameshift")):
            code, out, _ = run("mutate", o, mut)
            self.assertEqual(code, 0)
            self.assertIn(expected, out)

    def test_pipeline_writes_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "report.txt"
            source = Path(tmp) / "small.fasta"
            source.write_text(SMALL, encoding="utf-8")
            code, out, _ = run("pipeline", "--fasta", str(source), "--enzyme", "GAATTC",
                               "--output", str(target))
            self.assertEqual(code, 0)
            text = target.read_text(encoding="utf-8")
            self.assertIn("input: small.fasta", text)
            self.assertNotIn(tmp, text)
            self.assertEqual(text, pipeline.run_pipeline(SMALL, "GAATTC", input_label="small.fasta"))

    def test_pdp_commands_agree(self):
        _, brute, _ = run("pdp-brute", *"2 2 3 3 4 5 6 7 8 10".split())
        _, bb, _ = run("pdp-bb", *"2 2 3 3 4 5 6 7 8 10".split())
        for sol in ("{0, 2, 4, 7, 10}", "{0, 3, 6, 8, 10}"):
            self.assertIn(sol, brute)
            self.assertIn(sol, bb)
        self.assertIn("calls=7", bb)

    def test_reversals_and_pancake(self):
        code, out, _ = run("reversals", "6", "1", "2", "3", "4", "5")
        self.assertEqual(code, 0)
        self.assertIn("Exact reversal distance (BFS): 2", out)
        self.assertIn("Approximation ratio: 2.50", out)
        code, out, _ = run("pancake", "3", "1", "4", "2")
        self.assertEqual(code, 0)
        self.assertIn("Flips used: 4", out)

    def test_motif_search_greedy_vs_optimal(self):
        code, out, _ = run("motif-search", "--seqs", "GGCACGTCAATA", "CGGTTCAATGCC", "CTACTGCATGCT",
                           "CTTGTGGTTCAT", "-l", "4")
        self.assertEqual(code, 0)
        self.assertIn("score=13", out)
        self.assertIn("score=14", out)

    def test_errors_exit_one_without_traceback(self):
        for args in (["fasta", "no_such_file.fasta"], ["translate", "ATGXYZ"], ["pdp-bb", "1", "2"],
                     ["reversals", "1", "1", "2"], ["motif-search", "--seqs", "ACGT", "-l", "2"],
                     ["digest", "ATGC", "--enzyme", "GAATTC", "--cut-offset", "99"]):
            code, _, err = run(*args)
            self.assertEqual(code, 1, args)
            self.assertTrue(err.startswith("Error:"), args)
            self.assertNotIn("Traceback", err)

    def test_missing_arguments_exit_two(self):
        self.assertEqual(run("digest", "ATGC")[0], 2)
        self.assertEqual(run()[0] in (1, 2), True)


if __name__ == "__main__":
    unittest.main()
