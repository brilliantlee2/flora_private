import gzip
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "nextflow/upstream.py"
BIN = ROOT / "target/release"
FIXTURE = ROOT / "tests/fixtures/workflows/single"


class UpstreamTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="flora nf ")
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name).resolve()
        self.env = {**os.environ, "PATH": str(self.work) + os.pathsep + os.environ["PATH"]}
        (self.work / "full.fq.gz").write_bytes(gzip.compress((FIXTURE / "reads.fastq").read_bytes()))
        for name in ("genome.fa", "genes.bed"):
            (self.work / name).symlink_to(FIXTURE / "ref" / name)

    def invoke(self, *args):
        return subprocess.run([sys.executable, RUNNER, *args], cwd=self.work,
                              capture_output=True, text=True, timeout=15, env=self.env)

    def executable(self, name, text):
        path = self.work / name
        path.write_text("#!/bin/sh\nset -eu\n" + text)
        path.chmod(0o755)

    @unittest.skipUnless(all((BIN / name).is_file() for name in ("flora", "generate_26bp_whitelists"))
                         and shutil.which("samtools") and shutil.which("minimap2"),
                         "requires compiled Flora, samtools, and minimap2")
    def test_stream_matches_checkpointed_alignment(self):
        subprocess.run([BIN / "generate_26bp_whitelists", "--barcode-list-10bp",
                        FIXTURE / "barcodes_10bp.txt", "--out-3p", "bc3.txt", "--out-5p", "bc5.txt"],
                       check=True, cwd=self.work, capture_output=True)
        common = ["--threads", "4", "--genome-aligner", "minimap2"]
        barcode = ["--exp-cells", "10", "--min-q", "2", "--max-ed", "2", "--pair-min", "1"]
        streamed = self.invoke("stream", *common, *barcode)
        self.assertEqual(streamed.returncode, 0, streamed.stderr)
        self.assertFalse((self.work / "cdna.fastq.gz").exists())
        self.assertFalse(any(path.is_fifo() for path in self.work.rglob("*")))
        for name in ("upstream", "aligned.bam", "aligned.bam.bai"):
            (self.work / name).rename(self.work / ("stream-" + name))
        analyzed = self.invoke("analyze", *common, *barcode)
        self.assertEqual(analyzed.returncode, 0, analyzed.stderr)
        self.assertFalse((self.work / "aligned.bam").exists())
        cdna = (self.work / "cdna.fastq.gz").read_bytes()
        self.assertTrue(gzip.decompress(cdna))
        aligned = self.invoke("align", *common)
        self.assertEqual(aligned.returncode, 0, aligned.stderr)
        self.assertEqual(cdna, (self.work / "cdna.fastq.gz").read_bytes())
        for name in ("read_assigned_cell.csv.gz", "barcode_to_cell.csv", "barcode_validity_summary.tsv",
                     "read_qc_summary.json", "full_length_fastq_count.txt"):
            self.assertEqual((self.work / "upstream" / name).read_bytes(),
                             (self.work / "stream-upstream" / name).read_bytes())
        def records(name):
            self.assertGreater((self.work / (name + ".bai")).stat().st_size, 0)
            return subprocess.check_output(["samtools", "view", name], cwd=self.work)
        expected = records("stream-aligned.bam")
        self.assertTrue(expected)
        self.assertEqual(expected, records("aligned.bam"))

    def test_bonefish_index_needs_persisted_fastq(self):
        (self.work / "genome.mmi").write_bytes(b"index")
        result = self.invoke("stream", "--mmi", "--genome-aligner", "bonefish")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("analyze", result.stderr)
        self.assertIn("align", result.stderr)

    def test_requested_scratch_is_used_and_cleaned_on_failure(self):
        scratch = self.work / "external scratch"
        self.executable("flora", """
test "$FLORA_TRIM_CACHE_DIR" = "$TMPDIR"
test -d "$TMPDIR"
echo "$TMPDIR" > location.txt
exit 32
""")
        result = self.invoke("analyze", "--temp-dir", scratch, "--bin-dir", self.work)
        self.assertEqual(result.returncode, 32, result.stderr)
        self.assertEqual(Path((self.work / "location.txt").read_text().strip()).parent, scratch)
        self.assertEqual(list(scratch.iterdir()), [])

    def test_version_check_rejects_wrong_bonefish_before_launch(self):
        self.executable("other", "echo 'bonefish 0.4.0'")
        result = self.invoke("stream", "--bonefish-bin", self.work / "other")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("bonefish 0.5.0", result.stderr)
        self.assertFalse((self.work / "upstream").exists())

    def test_staged_symlink_is_never_overwritten(self):
        (self.work / "aligned.bam").symlink_to("full.fq.gz")
        original = (self.work / "full.fq.gz").read_bytes()
        result = self.invoke("stream", "--genome-aligner", "minimap2")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("overwrite", result.stderr)
        self.assertTrue((self.work / "aligned.bam").is_symlink())
        self.assertEqual((self.work / "full.fq.gz").read_bytes(), original)

    def test_empty_index_prevents_publication_even_after_zero_exit(self):
        (self.work / "cdna.fastq.gz").write_bytes(b"test")
        self.executable("minimap2", "echo bam")
        self.executable("samtools", """
if [ "$1" = view ]; then exec cat; fi
while [ "$1" != -o ]; do shift; done
cat > "${2%##idx##*}"
: > "${2#*##idx##}"
""")
        result = self.invoke("align", "--genome-aligner", "minimap2")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("empty output: aligned.bam.bai", result.stderr)
        self.assertFalse((self.work / "aligned.bam").exists())

    def test_early_mapper_failure_does_not_block_fifo_or_leave_results(self):
        for name in ("bc3.txt", "bc5.txt"):
            (self.work / name).write_text("ACGT\n")
        self.executable("flora", """
while [ "$1" != --alignment-fastq ]; do shift; done
exec dd if=/dev/zero of="$2" bs=65536 count=64
""")
        self.executable("minimap2", "echo 'mapper stopped' >&2; exit 31")
        self.executable("samtools", "exec cat")
        result = self.invoke("stream", "--genome-aligner", "minimap2", "--bin-dir", self.work)
        self.assertEqual(result.returncode, 31, result.stderr)
        self.assertIn("mapper stopped", result.stderr)
        self.assertFalse(any(path.is_fifo() for path in self.work.rglob("*")))
        self.assertFalse((self.work / "aligned.bam").exists())
        self.assertFalse((self.work / "upstream").exists())

    def test_failed_producer_unblocks_waiting_mapper(self):
        for name in ("bc3.txt", "bc5.txt"):
            (self.work / name).write_text("ACGT\n")
        self.executable("flora", "echo 'analyze failed' >&2; exit 35")
        self.executable("minimap2", "exec cat")
        self.executable("samtools", "exec cat")
        result = self.invoke("stream", "--genome-aligner", "minimap2", "--bin-dir", self.work)
        self.assertEqual(result.returncode, 35, result.stderr)
        self.assertFalse(any(path.is_fifo() for path in self.work.rglob("*")))

    def test_samtools_middle_stage_failure_propagates(self):
        (self.work / "cdna.fastq.gz").write_bytes(b"cdna")
        (self.work / "genome.mmi").write_bytes(b"index")
        self.executable("mapper name", """
if [ "$1" = --version ]; then echo 'bonefish 0.5.0'; exit; fi
echo "$*" >&2
echo stream
""")
        self.executable("samtools", """
if [ "$1" = view ] && [ "$3" = -F ]; then exit 43; fi
exec cat
""")
        result = self.invoke("align", "--mmi", "--bonefish-bin", self.work / "mapper name")
        self.assertEqual(result.returncode, 43, result.stderr)
        self.assertIn("genome.mmi cdna.fastq.gz", result.stderr)
        self.assertFalse((self.work / "aligned.bam").exists())


if __name__ == "__main__":
    unittest.main()
