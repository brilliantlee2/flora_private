"""Local DSL2 acceptance tests; opt in after building Flora and installing Nextflow."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class SettingsTests(unittest.TestCase):
    def reject(self, message, **params):
        r = subprocess.run([sys.executable, ROOT / "nextflow/resolve.py"], input=json.dumps(params),
                           capture_output=True, text=True)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn(message, r.stderr)

    def test_invalid_parameters_fail_before_submitting_work(self):
        self.reject("sample_id", sample_id="../bad")
        self.reject("threads", threads=0)
        self.reject("ont_jobs", cluster_threads=2, ont_jobs=3)
        self.reject("dominance_min", dominance_min="nan")
        self.reject("Unknown", exp_cell=45)
        self.reject("exactly one", fastq_dir="input", full_length_fastq="other")
        self.reject("mode", mode="invalid")
        self.reject("ont_writeback", ont_writeback="invalid")
        self.reject("stage", ont_mode="stage", ont_writeback="stream")

    def test_prevent_cross_sample_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            qc = Path(tmp) / "qc"
            qc.mkdir()
            (qc / "other.parameters.tsv").write_text("Parameter\tValue\nsample_id\tother\n")
            self.reject("different sample", sample_id="mine", outdir=tmp, fastq="in",
                        ref_dir=str(ROOT / "tests/fixtures/workflows/single/ref"))


@unittest.skipUnless(os.environ.get("FLORA_TEST_NEXTFLOW"), "set FLORA_TEST_NEXTFLOW=1 for real DSL2 runs")
class WorkflowTests(unittest.TestCase):
    def test_recovery_and_parity(self):
        from nf_fixture import make_fixture, run_original, compare_results
        with tempfile.TemporaryDirectory(prefix="flora-nf-") as tmp:
            root = Path(tmp)
            make_fixture(root)
            run_original(root, Path(os.environ.get("FLORA_BASELINE_BIN", ROOT / "target/release/flora")))
            (root / "raw/reads2.fq.gz").rename(root / "raw/reads2.FASTQ.gz")
            args = ["nextflow", "run", str(ROOT / "main.nf"), "--sample_id", "tiny",
                    "--fastq_dir", str(root / "raw"), "--ref_dir", str(root / "ref"),
                    "--barcode_list_10bp", str(root / "barcodes.txt"), "--exp_cells", "1",
                    "--pair_min", "1", "--threads", "2", "--cluster_threads", "2",
                    "--glycine_threads", "2", "--glycine_jobs", "1"]

            def launch(name, *extra, fail=False):
                trace = root / (name + ".tsv")
                proc = subprocess.run([*args, "-with-trace", str(trace), *extra], cwd=root,
                                      stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=300)
                self.assertEqual(proc.returncode != 0, fail, proc.stdout)
                with trace.open() as f:
                    return {row["name"]: row["status"] for row in csv.DictReader(f, delimiter="\t")}

            def check_writeback(outdir, expected):
                with (root / outdir / "qc/tiny.parameters.tsv").open() as f:
                    parameters = dict(csv.reader(f, delimiter="\t"))
                self.assertEqual(parameters["ont_writeback"], expected)

            stage = launch("stage", "--ont_mode", "stage", "--outdir", "first")
            self.assertEqual(stage["ONT_FEATURES"], "COMPLETED")
            check_writeback("first", "sqlite")
            compare_results(root / "baseline", root / "first")
            # Inject faults in the executor, without changing any task script or inputs.
            for phase, name, target in [
                ("chr", "ONT_CHROMOSOME", "ONT_CHROMOSOME (1)"),
                ("gather", "ONT_GATHER", "ONT_GATHER"),
                ("umi", "UMI_CLUSTER", "UMI_CLUSTER"),
                ("report", "REPORT", "REPORT"),
            ]:
                cfg = root / (phase + ".config")
                fault = 'if grep -q -- "--number 1 " .command.sh; then exit 42; fi' if phase == 'chr' else 'exit 42'
                cfg.write_text("process { withName: " + name + " { beforeScript = '" + fault + "' } }\n")
                statuses = launch(phase, "-resume", "-c", str(cfg), "--ont_jobs", "2", fail=True)
                self.assertEqual(statuses[target], "FAILED", statuses)
                if phase == "gather":
                    self.assertEqual(statuses["ONT_CHROMOSOME (0)"], "CACHED", statuses)
                    self.assertEqual(statuses["ONT_CHROMOSOME (1)"], "COMPLETED", statuses)
                if phase == "umi":
                    self.assertEqual(statuses["ONT_CHROMOSOME (0)"], "CACHED", statuses)
                    self.assertEqual(statuses["ONT_CHROMOSOME (1)"], "CACHED", statuses)
                    self.assertEqual(statuses["ONT_GATHER"], "COMPLETED", statuses)
                if phase == "report":
                    self.assertEqual(statuses["ONT_GATHER"], "CACHED", statuses)
                    self.assertEqual(statuses["UMI_CLUSTER"], "COMPLETED", statuses)

            completed = launch("recovered", "-resume", "--ont_jobs", "2")
            self.assertEqual(completed["REPORT"], "COMPLETED")
            self.assertEqual({task for task, state in completed.items() if state != "CACHED"}, {"REPORT"})
            check_writeback("results", "stream")
            compare_results(root / "baseline", root / "results")
            repeated = launch("repeat", "-resume", "--ont_jobs", "2")
            self.assertEqual(len(repeated), 17)
            self.assertEqual(set(repeated.values()), {"CACHED"})
            self.assertFalse(list((root / "work").glob("*/*/cdna.fastq.gz")))
            self.assertFalse(list((root / "results").rglob("read_assigned_cell*")))
            # Loss of a file inside a cached shard must invalidate that task, even
            # if the parent still exists. The other chromosome stays reusable.
            shard = next((root / "work").glob("*/*/shard_00000/features.tsv.gz"))
            shard.rename(root / "lost.gz")
            repaired = launch("repair", "-resume", "--ont_jobs", "2")
            self.assertEqual(repaired["ONT_CHROMOSOME (0)"], "COMPLETED")
            self.assertEqual(repaired["ONT_CHROMOSOME (1)"], "CACHED")
            compare_results(root / "baseline", root / "results")
            fallback = launch("fallback", "-resume", "--ont_jobs", "2", "--ont_writeback", "sqlite",
                              "--outdir", "fallback")
            for task in ("STREAM_ALIGN", "ONT_PREPARE"):
                self.assertEqual(fallback[task], "CACHED", fallback)
            for task in ("ONT_CHROMOSOME (0)", "ONT_CHROMOSOME (1)", "ONT_GATHER"):
                self.assertEqual(fallback[task], "COMPLETED", fallback)
            check_writeback("fallback", "sqlite")
            compare_results(root / "baseline", root / "fallback")
            changed = launch("change", "-resume", "--ont_jobs", "2", "--stringtie_opts=-c 2.1")
            self.assertEqual(changed["STREAM_ALIGN"], "CACHED")
            self.assertEqual(changed["ONT_CHROMOSOME (0)"], "COMPLETED")
            checkpoint = launch("checkpoint", "-resume", "--mode", "checkpoint", "--outdir", "separate")
            self.assertEqual(checkpoint["ALIGN"], "COMPLETED")
            compare_results(root / "baseline", root / "separate")
            supplied = root / "baseline/glycine/tiny.full-length-plus-rescued.fq.gz"
            start = args.index("--fastq_dir")
            args[start:start + 2] = ["--full_length_fastq", str(supplied)]
            inline = launch("inline", "-resume", "--ont_inline_cb_ur", "--outdir", "inline")
            self.assertNotIn("GLYCINE", inline)
            self.assertNotIn("TAG_BAM", inline)
            compare_results(root / "baseline", root / "inline")
