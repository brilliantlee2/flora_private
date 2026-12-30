import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "read_qc_summary.py"


class ReadYieldTests(unittest.TestCase):
    def summarize(self, lengths, points=300):
        with tempfile.TemporaryDirectory() as temp:
            fastq = Path(temp) / "reads.fastq"
            output = Path(temp) / "qc.json"
            with fastq.open("w") as handle:
                for i, length in enumerate(lengths):
                    handle.write(f"@r{i}\n{'A' * length}\n+\n{'I' * length}\n")
            subprocess.run(
                [
                    sys.executable, str(SCRIPT), "--fastq", str(fastq),
                    "--output-json", str(output), "--curve-points", str(points),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            return json.loads(output.read_text())["yield_above_length"]

    def test_inclusive_cutoffs_merge_equal_lengths(self):
        data = self.summarize([2000, 1000, 3000, 2000])
        self.assertEqual(data["x_kb"], [3, 2, 1])
        self.assertEqual(data["y_gb"], [3e-6, 7e-6, 8e-6])
        self.assertEqual(data["n50_bp"], 2000)
        self.assertEqual(data["total_gb"], 8e-6)

    def test_single_length_has_one_point_with_all_bases(self):
        data = self.summarize([202] * 40)
        self.assertEqual(data["x_kb"], [0.202])
        self.assertEqual(data["y_gb"], [8080 / 1e9])

    def test_subsampling_keeps_endpoints_and_unsampled_bases(self):
        data = self.summarize([1000, 2000, 2000, 3000, 4000], points=3)
        self.assertEqual(data["x_kb"], [4, 3, 1])
        self.assertEqual(data["y_gb"], [4e-6, 7e-6, 12e-6])
        self.assertEqual(data["n50_bp"], 3000)
