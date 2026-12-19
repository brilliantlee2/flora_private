import csv
import gzip
import importlib.util
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from xml.etree import ElementTree
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "nextflow/qc.py"
FIXTURE = ROOT / "tests/fixtures/workflows/single"
ORACLE = FIXTURE / "oracles/skip_isoform/output"


class QcStagesTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="flora qc ")
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name).resolve()

    def invoke(self, *args):
        return subprocess.run([sys.executable, SCRIPT, *args], cwd=self.work, capture_output=True,
                              text=True, timeout=90)

    def test_reject_path_in_sample_name(self):
        result = self.invoke("report", "--sample", "../outside", "--species", "human")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("sample", result.stderr)

    def test_glycine_log_without_stats_is_not_a_skipped_run(self):
        (self.work / "glycine.log").write_text("ran glycine\n")
        result = self.invoke("metrics", "--sample", "tiny")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("glycine.stats", result.stderr)
        self.assertFalse((self.work / "qc").exists())

    def inputs(self):
        inputs = {
            "aligned.bam": "alignment/fixture_single.aligned.sorted.bam",
            "aligned.bam.bai": "alignment/fixture_single.aligned.sorted.bam.bai",
            "read_tags.tsv": "alignment/fixture_single.read_tags.tsv",
            "cell_umi_gene.tsv": "matrix/fixture_single.cell_umi_gene.tsv",
            "bc3.txt": "barcodes/barcode_3prime_26bp.txt",
            "bc5.txt": "barcodes/barcode_5prime_26bp.txt",
            "saturation.tsv": "qc/fixture_single.saturation.tsv",
            "saturation.png": "qc/fixture_single.saturation_curves.png",
            "cluster.tsv": "matrix/fixture_single.rna_cluster.tsv",
            "parameters.tsv": "qc/fixture_single.parameters.tsv",
        }
        for name, src in inputs.items():
            shutil.copyfile(ORACLE / src, self.work / name)
        (self.work / "transcript.tsv").write_text("fixture_single_12\tAssigned\t.\t.\tT1\n")
        (self.work / "full.fq.gz").write_bytes(gzip.compress((FIXTURE / "reads.fastq").read_bytes()))
        upstream = self.work / "upstream"
        upstream.mkdir()
        for name in ("barcode_to_cell.csv", "barcode_counts_3p.tsv", "barcode_counts_5p.tsv",
                     "barcode_validity_summary.tsv", "whitelist_3p.csv", "whitelist_5p.csv"):
            shutil.copyfile(ORACLE / "upstream" / name, upstream / name)
        shutil.copyfile(ORACLE / "qc/fixture_single.read_qc_summary.json", upstream / "read_qc_summary.json")
        (upstream / "full_length_fastq_count.txt").write_text("24\n")

    @unittest.skipUnless((ROOT / "target/release/rna_qc_metrics").is_file()
                         and all(importlib.util.find_spec(m) for m in ("pandas", "seaborn", "matplotlib")),
                         "requires compiled RNA metrics and Python plotting dependencies")
    def test_metrics_and_report_match_glycine_or_full_length_counts(self):
        root = self.work
        for glycine in (True, False):
            with self.subTest(glycine=glycine):
                self.work = root / str(glycine)
                self.work.mkdir()
                self.inputs()
                if glycine:
                    (self.work / "glycine.log").write_text("Processing reads\n")
                    (self.work / "glycine.stats").write_text(
                        "Summary\nType\tRead_count\tRead_proportion(%)\n"
                        "Total\t47\t100\nLength-filtered\t10\t21\nQC-filtered\t2\t4\nFull-length\t24\t51\n")
                inputs = {p: p.read_bytes() for p in self.work.rglob("*") if p.is_file()}
                result = self.invoke("metrics", "--sample", "tiny", "--threads", "2", "--exp-cells", "2")
                self.assertEqual(result.returncode, 0, result.stderr)
                qc = self.work / "qc"
                with (qc / "tiny.rna_qc_metrics.tsv").open() as handle:
                    metrics = dict(csv.reader(handle, delimiter="\t"))
                self.assertEqual(metrics["Input reads"], "47" if glycine else "24")
                self.assertEqual(metrics["Full length reads"], "24")
                self.assertEqual(metrics["Transcript assigned reads"], "1")
                for name in ("tiny.rna_violin_plot.png", "tiny.per_cell_qc.tsv",
                             "tiny.single_cell_report_metrics.tsv", "tiny.read_qc_summary.json",
                             "tiny.full_length_fastq_count.txt"):
                    self.assertGreater((qc / name).stat().st_size, 0)
                for end in (3, 5):
                    self.assertTrue((self.work / f"knees/knee_plot_{end}p.png").is_file())
                result = self.invoke("report", "--sample", "tiny", "--species", "human")
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn("tiny", (self.work / "tiny.single_cell_report.html").read_text())
                with zipfile.ZipFile(self.work / "metrics_summary.xlsx") as xlsx:
                    sheet = ElementTree.fromstring(xlsx.read("xl/worksheets/sheet1.xml"))
                rows = [["".join(cell.itertext()) for cell in row] for row in sheet.findall(".//{*}row")]
                data = dict(zip(*rows))
                self.assertEqual(data["species"], "human")
                self.assertEqual(data["Raw reads"], "47" if glycine else "24")
                self.assertEqual(data["Clean reads"], "35" if glycine else "24")
                self.assertEqual(inputs, {p: p.read_bytes() for p in inputs})


if __name__ == "__main__":
    unittest.main()
