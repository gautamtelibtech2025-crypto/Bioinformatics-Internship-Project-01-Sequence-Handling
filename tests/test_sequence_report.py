import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from sequence_report import parse_fasta, summarize


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "sequence_report.py"
FIXTURE = ROOT / "tests" / "fixtures" / "edge_cases.fasta"


class SequenceReportTests(unittest.TestCase):
    def test_lowercase_ambiguous_and_empty_sequences(self):
        records = list(parse_fasta(FIXTURE))
        self.assertEqual(records, [
            ("lowercase", "ATGC"),
            ("ambiguous", "GGCNRY"),
            ("empty", ""),
            ("mixed", "ATGCNN"),
        ])
        self.assertEqual(summarize(*records[0])["gc_percent"], "50.00")
        self.assertEqual(summarize(*records[1]), {
            "sequence_id": "ambiguous", "length": 6, "gc_percent": "50.00",
            "A": 0, "T": 0, "G": 2, "C": 1,
        })
        self.assertEqual(summarize(*records[2])["gc_percent"], "0.00")

    def test_cli_writes_report_for_another_fasta(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "report.csv"
            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(FIXTURE), "-o", str(output)],
                capture_output=True, text=True, check=False,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            with output.open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 4)
            self.assertEqual(rows[2]["length"], "0")
            self.assertEqual(rows[3]["gc_percent"], "33.33")

    def test_invalid_input_does_not_create_report(self):
        for content in ("", "ACGT\n", ">id\nACGTX\n", ">\nACGT\n"):
            with self.subTest(content=content), tempfile.TemporaryDirectory() as directory:
                source = Path(directory) / "bad.fasta"
                output = Path(directory) / "report.csv"
                source.write_text(content, encoding="utf-8")
                result = subprocess.run(
                    [sys.executable, str(SCRIPT), str(source), "-o", str(output)],
                    capture_output=True, text=True, check=False,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Error:", result.stderr)
                self.assertFalse(output.exists())

    def test_missing_file_and_same_output_path(self):
        with tempfile.TemporaryDirectory() as directory:
            missing = Path(directory) / "missing.fasta"
            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(missing)],
                capture_output=True, text=True, check=False,
            )
            self.assertNotEqual(result.returncode, 0)
            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(FIXTURE), "-o", str(FIXTURE)],
                capture_output=True, text=True, check=False,
            )
            self.assertNotEqual(result.returncode, 0)


if __name__ == "__main__":
    unittest.main()
