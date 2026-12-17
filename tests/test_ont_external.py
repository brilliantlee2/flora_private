"""Small real-tool smoke test; runs when the assembly toolchain is on PATH."""

import argparse
import importlib.util
import os
from pathlib import Path
import random
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest import mock


TOOLS = ("samtools", "minimap2", "stringtie", "gffread", "gffcompare")
ROOT = Path(__file__).resolve().parents[1]


def stage_executables(directory):
    """Only accept the three named binaries from a trusted local build."""
    root = Path(directory).resolve(strict=True)
    owners = {0, os.geteuid()}
    writable = stat.S_IWGRP | stat.S_IWOTH
    # Check the entire resolved path. A sticky ancestor such as /tmp
    # protects the next (owner-checked) directory from replacement.
    for parent in (*reversed(root.parents), root):
        info = parent.lstat()
        sticky_ancestor = parent != root and info.st_mode & stat.S_ISVTX
        if (not stat.S_ISDIR(info.st_mode) or info.st_uid not in owners
                or (info.st_mode & writable and not sticky_ancestor)):
            raise ValueError(f"unsafe directory in FLORA_TEST_BIN_DIR: {parent}")
    stages = {}
    for name in ("cluster_umis_allbam", "cell_umi_gene_table", "isoform_expression"):
        path = root / name
        info = path.lstat()
        if (not stat.S_ISREG(info.st_mode) or info.st_uid not in owners
                or info.st_mode & (writable | stat.S_ISUID | stat.S_ISGID)
                or not os.access(path, os.X_OK)):
            raise ValueError(f"invalid executable in FLORA_TEST_BIN_DIR: {name}")
        stages[name] = str(path)
    return stages


def run_counting_stages(directory, root, tagged_bam, transcript_assigns):
    stages = stage_executables(directory)
    corrected = root / "corrected.bam"
    table, gene_matrix, tx_matrix = root / "table.tsv", root / "gene_matrix.tsv", root / "tx_matrix.tsv"
    commands = (
        [stages["cluster_umis_allbam"], "--cell_gene_max_reads", "0", "--output", corrected, tagged_bam],
        [stages["cell_umi_gene_table"], "--output", table, "--gene-expression-output", gene_matrix, corrected],
        [stages["isoform_expression"], "--output", tx_matrix, corrected, transcript_assigns],
    )
    env = {"PATH": os.defpath, "LC_ALL": "C", "TMPDIR": str(root)}
    for command in commands:
        subprocess.run(command, check=True, shell=False, cwd=root, env=env,
                       stdin=subprocess.DEVNULL, timeout=120)
    return table, gene_matrix, tx_matrix


class StagePathTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.bin = self.root / "stage binaries"
        self.bin.mkdir(mode=0o700)
        for name in ("cluster_umis_allbam", "cell_umi_gene_table", "isoform_expression"):
            (self.bin / name).touch(mode=0o700)

    def test_stage_rejects_world_writable_binary(self):
        (self.bin / "cluster_umis_allbam").chmod(0o702)
        with self.assertRaisesRegex(ValueError, "invalid executable"):
            stage_executables(self.bin)

    def test_stage_cannot_link_outside_selected_directory(self):
        self.check_link_rejected(sys.executable)

    def test_stage_cannot_redirect_to_a_different_stage(self):
        self.check_link_rejected(self.bin / "isoform_expression")

    def check_link_rejected(self, target):
        binary = self.bin / "cluster_umis_allbam"
        binary.unlink()
        binary.symlink_to(target)
        with self.assertRaisesRegex(ValueError, "invalid executable"):
            stage_executables(self.bin)

    def test_stage_rejects_group_writable_binary(self):
        (self.bin / "cell_umi_gene_table").chmod(0o720)
        with self.assertRaisesRegex(ValueError, "invalid executable"):
            stage_executables(self.bin)

    def test_stage_rejects_replaceable_directory(self):
        self.root.chmod(0o770)
        with self.assertRaisesRegex(ValueError, "FLORA_TEST_BIN_DIR"):
            stage_executables(self.bin)

    def test_stages_run_with_fixed_arguments_and_minimal_environment(self):
        with mock.patch.dict(os.environ, BASH_ENV="startup", LD_PRELOAD="inject", SECRET="private"), \
                mock.patch.object(subprocess, "run") as run:
            run_counting_stages(self.bin, self.root, self.root / "tagged.bam", self.root / "tx.tsv")
        self.assertEqual([call.args[0][0] for call in run.call_args_list],
                         [str(self.bin / name) for name in
                          ("cluster_umis_allbam", "cell_umi_gene_table", "isoform_expression")])
        for call in run.call_args_list:
            self.assertFalse(call.kwargs["shell"])
            self.assertTrue(call.kwargs["check"])
            self.assertEqual(call.kwargs["cwd"], self.root)
            self.assertEqual(call.kwargs["env"], {"PATH": os.defpath, "LC_ALL": "C", "TMPDIR": str(self.root)})

    def test_stages_are_validated_before_first_launch(self):
        (self.bin / "isoform_expression").chmod(0o600)
        with mock.patch.object(subprocess, "run") as run:
            with self.assertRaisesRegex(ValueError, "invalid executable"):
                run_counting_stages(self.bin, self.root, self.root / "tagged.bam", self.root / "tx.tsv")
            run.assert_not_called()


@unittest.skipUnless(all(shutil.which(tool) for tool in TOOLS), "requires ONT assembly toolchain")
class ExternalSmokeTests(unittest.TestCase):
    def test_assembly_remapping_and_primary_counting(self):
        import pysam

        spec = importlib.util.spec_from_file_location("ont_features_external", ROOT / "scripts/ont_features.py")
        mod = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = mod
        spec.loader.exec_module(mod)
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            genome = root / "genome.fa"
            rng = random.Random(42)
            dna = "".join(rng.choices("ACGT", k=5000))
            genome.write_text(f">chr1\n{dna}\n>chr2\n{dna[::-1]}\n")
            gtf = root / "genes.gtf"
            lines = []
            for chrom, gene, tx in [("chr1", "G1", "T1"), ("chr2", "G2", "T2")]:
                attr = f'gene_id "{gene}"; gene_name "{gene}"; transcript_id "{tx}";'
                for feature, start, end in [("transcript", 1001, 2000), ("exon", 1001, 1300), ("exon", 1601, 2000)]:
                    lines.append(f"{chrom}\ttest\t{feature}\t{start}\t{end}\t.\t+\t.\t{attr}\n")
            gtf.write_text("".join(lines))
            bam = root / "reads.bam"
            header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5000}, {"SN": "chr2", "LN": 5000}]}
            with pysam.AlignmentFile(bam, "wb", header=header) as out:
                for i in range(20):
                    rec = pysam.AlignedSegment(out.header)
                    rec.query_name = f"read{i}"
                    rec.query_sequence = dna[1000:1300] + dna[1600:2000]
                    rec.query_qualities = pysam.qualitystring_to_array("I" * 700)
                    rec.reference_id, rec.reference_start, rec.flag = 0, 1000, 0
                    rec.mapping_quality = 1 if i == 0 else 60
                    rec.cigarstring = "300M300N400M"
                    rec.set_tags([("CB", f"cell{i % 4}"), ("UR", "ACGTACGTAA"), ("XS", "+", "A")])
                    out.write(rec)
                # An isolated alignment outside chr2 annotation must not become a gene.
                rec = pysam.AlignedSegment(out.header)
                rec.query_name = "no_feature"
                rec.query_sequence = dna[::-1][3000:3700]
                rec.query_qualities = pysam.qualitystring_to_array("I" * 700)
                rec.reference_id, rec.reference_start, rec.flag = 1, 3000, 0
                rec.mapping_quality, rec.cigarstring = 60, "700M"
                rec.set_tags([("CB", "cell0"), ("UR", "CCCCCCCCCC")])
                out.write(rec)
            pysam.index(str(bam))
            args = argparse.Namespace(bam=bam, tagged_bam=bam, genome=genome, gtf=gtf,
                                      output_dir=root / "assembly", output_bam=root / "tagged.bam",
                                      gene_assigns=root / "gene.tsv", transcript_assigns=root / "tx.tsv",
                                      sample="test", threads=4, mapq=30, stringtie_opts="-c 2", save_intermediate=False)
            mod.run(args)
            genes = [line.split("\t") for line in args.gene_assigns.read_text().splitlines()]
            txs = [line.split("\t") for line in args.transcript_assigns.read_text().splitlines()]
            self.assertEqual(len(genes), 21)
            self.assertEqual(sum(row[1] == "Assigned" for row in genes), 19)
            self.assertEqual(sum(row[1] == "Assigned" for row in txs), 20)
            self.assertFalse(Path(str(genome) + ".fai").exists())
            self.assertFalse(list(args.output_dir.glob("ont-work-*")))
            self.assertTrue((args.output_dir / "test.transcriptome.fa.gz").is_file())
            # A stale link from a previous run must never select an old reference.
            (args.output_dir / "reference.fa").symlink_to(root / "missing-old-genome.fa")
            args.save_intermediate = True
            mod.run(args)
            serial_genes = args.gene_assigns.read_bytes()
            serial_txs = args.transcript_assigns.read_bytes()
            with pysam.AlignmentFile(args.output_bam) as handle:
                serial_records = [r.to_string() for r in handle]
            args.jobs = 2
            args.threads = 16
            args.temp_dir = root / "local_scratch"
            mod.run(args)
            self.assertEqual(args.gene_assigns.read_bytes(), serial_genes)
            self.assertEqual(args.transcript_assigns.read_bytes(), serial_txs)
            with pysam.AlignmentFile(args.output_bam) as handle:
                self.assertEqual([r.to_string() for r in handle], serial_records)
            self.assertFalse(list(args.temp_dir.iterdir()))
            saved = list((args.output_dir / "intermediates").glob("ont-work-*/chrom_00000/reference.gtf"))
            self.assertEqual(len(saved), 2)
            stage_dir = os.environ.get("FLORA_TEST_BIN_DIR")
            if stage_dir:
                table, gene_matrix, tx_matrix = run_counting_stages(
                    stage_dir, root, args.output_bam, args.transcript_assigns)
                self.assertEqual(len(table.read_text().splitlines()), 22)
                self.assertEqual(gene_matrix.read_text().splitlines()[1], "G1\t1\t1\t1\t1")
                self.assertEqual(tx_matrix.read_text().splitlines()[1], "T1\t1\t1\t1\t1")


if __name__ == "__main__":
    unittest.main()
