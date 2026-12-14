import gzip, tempfile, unittest
from pathlib import Path
import importlib.util

SCRIPT = Path(__file__).parents[1] / "deblur" / "prepare_deblur.py"
spec = importlib.util.spec_from_file_location("prep", SCRIPT)
prep = importlib.util.module_from_spec(spec); spec.loader.exec_module(prep)

class TestFastq(unittest.TestCase):
    def test_reads_gzip_fastq(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"x.fastq.gz"
            with gzip.open(p,"wt") as f:
                f.write("@r1\nACGT\n+\nIIII\n")
            records = list(prep.fastq_records(p))
            self.assertEqual(records[0][1],"ACGT")
    def test_rejects_bad_quality_length(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"bad.fastq"
            p.write_text("@r1\nACGT\n+\nIII\n")
            with self.assertRaises(ValueError):
                list(prep.fastq_records(p))

if __name__ == "__main__":
    unittest.main()
