import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parents[1]
SRC_DIR = ROOT_DIR / "src"
DATA_FASTA = ROOT_DIR / "data" / "example.fasta"

if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from biotoolkit import cli, pipeline
from biotoolkit.repl import Repl

EXPECTED_SECTIONS = (
    "[1] FASTA summary",
    "[2] Restriction sites",
    "[3] Digest fragments",
    "[4] Partial digest reconstruction",
    "[5] Motif analysis",
    "[6] Rearrangement demo",
)


def run_cli(argv: list[str]) -> tuple[int, str, str]:
    """Run cli.main(argv) and capture (exit_code, stdout, stderr)."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli.main(argv)
    return code, out.getvalue(), err.getvalue()


class TestPipelineConsistency(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp_dir = Path(tmp.name)

    def _assert_cli_matches_repl(
        self, fasta_path: Path, enzyme: str, motif_len: int = 4, window: int = 20
    ):
        cli_file = self.tmp_dir / "cli_report.txt"
        repl_file = self.tmp_dir / "repl_report.txt"

        code, _, err = run_cli([
            "pipeline",
            "--fasta", str(fasta_path),
            "--enzyme", enzyme,
            "--cut-offset", "1",
            "--motif-len", str(motif_len),
            "--window", str(window),
            "--output", str(cli_file),
        ])
        self.assertEqual(code, 0, msg=err)

        repl = Repl()
        repl.variables["fasta_text"] = fasta_path.read_text(encoding="utf-8")
        report = repl.execute(
            f'pipeline(fasta_text, "{enzyme}", cut_offset=1, '
            f'motif_len={motif_len}, window={window}, input_label="{fasta_path.name}")'
        )
        self.assertFalse(report.startswith("Error:"), msg=report)

        repl_file.write_text(
            report if report.endswith("\n") else report + "\n",
            encoding="utf-8",
            newline="\n",
        )

        cli_bytes = cli_file.read_bytes()
        self.assertGreater(len(cli_bytes), 0)
        self.assertEqual(cli_bytes, repl_file.read_bytes())

    def test_deterministic_and_has_all_sections(self):
        text = DATA_FASTA.read_text(encoding="utf-8")
        kwargs = dict(enzyme="GAATTC", cut_offset=1, motif_len=4, window=20, input_label="example.fasta")

        r1 = pipeline.run_pipeline(text, **kwargs)
        r2 = pipeline.run_pipeline(text, **kwargs)
        self.assertEqual(r1, r2)

        for section in EXPECTED_SECTIONS:
            with self.subTest(section=section):
                self.assertIn(section, r1)

    def test_example_fasta_cli_vs_repl(self):
        self._assert_cli_matches_repl(DATA_FASTA, enzyme="GAATTC")

    def test_lowercase_and_zero_cut_cli_vs_repl(self):
        edge_fasta = self.tmp_dir / "lower.fasta"
        edge_fasta.write_text(">s1\natgcgttagcatgcgttagc\n>s2\ncgatcgatcgatcgatcgat\n", encoding="utf-8")
        self._assert_cli_matches_repl(edge_fasta, enzyme="GGGGGG", motif_len=4, window=10)


# bonus
class TestInterfaces(unittest.TestCase):
    def test_repl_workflow(self):
        repl = Repl()
        self.assertIn("seq =", repl.execute('set seq = "ATGCGTTAGC"'))
        self.assertIn("seq =", repl.execute("ls"))
        self.assertEqual(repl.execute("reverse_complement(seq)"), "'GCTAACGCAT'")
        self.assertIn("Commands:", repl.execute("help"))
        self.assertTrue(repl.execute("unknown_fn(1)").startswith("Error:"))
        repl.execute("quit")
        self.assertTrue(repl.done)

    def test_cli_subcommands(self):
        cases = [
            (["translate", "ATGGCTTGGGGGTA"], "MAWG"),
            (["mutate", "ATGGCTTAA", "ATGGCCTAA"], "Silent"),
            (["pdp-bb", "2", "2", "3", "3", "4", "5", "6", "7", "8", "10"], "Solutions: 2"),
            (["reversals", "6", "1", "2", "3", "4", "5"], "Reversals used: 5"),
        ]
        for argv, expected in cases:
            with self.subTest(cmd=argv[0]):
                code, out, err = run_cli(argv)
                self.assertEqual(code, 0, msg=err)
                self.assertIn(expected, out)


if __name__ == "__main__":
    unittest.main()