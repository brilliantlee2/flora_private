"""Exercise both shell entrypoints with stub executables and no mapping tools."""

import json
import subprocess
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RUNNERS = ("run_all.sh", "run_all_mixed_species.sh")


class WhitelistModeTests(unittest.TestCase):
    def test_shell_rejects_invalid_or_missing_value_before_processing(self):
        for runner in RUNNERS:
            for args in ([], ["auto"], [""]):
                with self.subTest(runner=runner, args=args):
                    result = subprocess.run(
                        ["bash", ROOT / runner, "--barcode-whitelist-mode", *args],
                        capture_output=True, text=True, timeout=5,
                    )
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("--barcode-whitelist-mode must be core or paired", result.stderr)

    def test_shell_forwards_and_records_effective_mode(self):
        for runner in RUNNERS:
            for rust in (True, False):
                for mode in (None, "core", "paired"):
                    with self.subTest(runner=runner, rust=rust, mode=mode):
                        self.check_workflow(runner, rust, mode)

    def check_workflow(self, runner, rust, mode):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / runner).write_bytes((ROOT / runner).read_bytes())
            for name in ("genome.fa", "genes.bed", "chrom_sizes.tsv", "genes.gtf",
                         "BC_1536.txt", "reads.fq"):
                (root / name).touch()
            scripts = root / "scripts"
            scripts.mkdir()
            for item in (ROOT / "scripts").iterdir():
                if item.is_file():
                    (scripts / item.name).touch()
            (scripts / "generate_26bp_whitelists.py").write_text(
                "import pathlib, sys\n"
                "for flag in ['--out-3p', '--out-5p']:\n"
                "    pathlib.Path(sys.argv[sys.argv.index(flag)+1]).touch()\n"
            )
            stub = root / "main.py"
            stub.write_text(
                "#!/usr/bin/env python3\n"
                "import pathlib, json, os, sys\n"
                "if sys.argv[0].endswith('/flora'):\n"
                "    assert os.environ['FLORA_INTERNAL_WORKFLOW'] == '1'\n"
                "out = pathlib.Path(sys.argv[sys.argv.index('--out_dir')+1])\n"
                "(out / 'args.json').write_text(json.dumps(sys.argv[1:]))\n"
                "(out / 'read_assigned_cell.csv').touch()\n"
                "(out / 'barcode_validity_summary.tsv').touch()\n"
            )
            if rust:
                exe = root / "target/release/flora"
                exe.parent.mkdir(parents=True)
                exe.write_bytes(stub.read_bytes())
                exe.chmod(0o755)
            args = ["bash", runner, "--upstream-only", "--skip-glycine",
                    "--full-length-fastq", "reads.fq", "--ref-dir", ".", "--out-dir", "out"]
            if mode:
                args += ["--barcode-whitelist-mode", mode]
            result = subprocess.run(args, cwd=root, capture_output=True, text=True, timeout=10)
            out = root / "out"
            captured = out / "upstream/args.json"
            if not rust and mode == "paired":
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("paired requires the Flora Rust executable", result.stderr)
                self.assertFalse(captured.exists())
                return
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            resolved = mode or ("paired" if rust else "core")
            actual = json.loads(captured.read_text())
            self.assertEqual(actual[0], "reads.fq")
            if rust:
                self.assertEqual(actual[actual.index("--barcode-whitelist-mode") + 1], resolved)
            else:
                self.assertNotIn("--barcode-whitelist-mode", actual)
                if mode is None:
                    self.assertIn("Python fallback uses --barcode-whitelist-mode core", result.stderr)
            self.assertIn(f"Barcode whitelist mode: {resolved}", (out / "logs/02_dual_barcode.log").read_text())


if __name__ == "__main__":
    unittest.main()
