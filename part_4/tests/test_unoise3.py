import tempfile
import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "unoise3"))
from run_unoise3 import append_sample_label, count_fasta


class UnoiseComponentTests(unittest.TestCase):
    def test_sample_labels_are_added(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "in.fa"
            output = Path(tmp) / "out.fa"
            source.write_text(">read1\nACGT\n>read2 description\nTGCA\n")
            output.write_text("")
            append_sample_label(source, output, "SAMPLE_1")
            text = output.read_text()
            self.assertIn(">read1;sample=SAMPLE_1;", text)
            self.assertIn(">read2;sample=SAMPLE_1;", text)

    def test_fasta_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x.fa"
            path.write_text(">a\nACGT\n>b\nTGCA\n")
            self.assertEqual(count_fasta(path), 2)


if __name__ == "__main__":
    unittest.main()
