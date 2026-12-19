"""Chromosome boundaries, failed outputs and parity with the single-process ONT backend."""

from contextlib import redirect_stderr
import gzip
import importlib.util
import io
import json
from pathlib import Path
import random
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

import pysam


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("ont_shards", ROOT / "scripts/ont_features.py")
MOD = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MOD
SPEC.loader.exec_module(MOD)
TOOLS = ("samtools", "minimap2", "stringtie", "gffread", "gffcompare")


class ShardTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.plan = self.root / "plan"
        self.shards = self.root / "shards"
        self.shards.mkdir()
        self.bam = self.root / "reads.bam"
        self.genome = self.root / "genome.fa"
        self.gtf = self.root / "genes.gtf"
        # The order of BAM references, annotation records, and completed tasks all differ.
        rng = random.Random(13)
        self.dna = {c: "".join(rng.choices("ACGT", k=5000)) for c in ("chr1", "chr2", "chr3", "chr4")}
        self.genome.write_text("".join(f">{c}\n{dna}\n" for c, dna in self.dna.items()))
        pysam.faidx(str(self.genome))
        with self.gtf.open("w") as handle:
            for chrom in ("chr2", "chr3", "chr1", "chr4"):
                attr = f'gene_id "G{chrom}"; transcript_id "T{chrom}";'
                for feature, start, end in (("transcript", 1001, 2000), ("exon", 1001, 1300), ("exon", 1601, 2000)):
                    handle.write(f"{chrom}\ttest\t{feature}\t{start}\t{end}\t.\t+\t.\t{attr}\n")
        self.write_bam()

    def write_bam(self, empty=False, duplicate=False):
        header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": c, "LN": len(s)} for c, s in self.dna.items()]}
        with pysam.AlignmentFile(self.bam, "wb", header=header) as out:
            for chrom in (() if empty else ("chr1", "chr2", "chr4")):
                dna = self.dna[chrom]
                sparse = chrom == "chr4"
                for i in range(1 if sparse else 10):
                    rec = pysam.AlignedSegment(out.header)
                    rec.query_name = f"r{i}" if duplicate else f"{chrom}-r{i}"
                    rec.query_sequence = dna[3000:3700] if sparse else dna[1000:1300] + dna[1600:2000]
                    rec.query_qualities = pysam.qualitystring_to_array("I" * 700)
                    rec.reference_name = chrom
                    rec.reference_start = 3000 if sparse else 1000
                    rec.mapping_quality = 60
                    rec.cigarstring = "700M" if sparse else "300M300N400M"
                    rec.set_tags([("CB", "cell"), ("UR", "ACTG"), ("XS", "+", "A")])
                    out.write(rec)
        pysam.index(str(self.bam))

    def invoke(self, *args):
        with redirect_stderr(io.StringIO()):
            MOD.main(list(map(str, args)))

    def prepare(self, *extra):
        self.invoke("prepare", "--bam", self.bam, "--gtf", self.gtf, "--output-dir", self.plan, *extra)
        return json.loads((self.plan / "manifest.json").read_text())["chromosomes"]

    def chromosome(self, number, *extra):
        self.invoke("chromosome", "--plan", self.plan, "--number", number,
                    "--bam", self.bam, "--genome", self.genome, "--threads", 4,
                    "--output-dir", self.shards / f"shard_{number:05d}", *extra)

    def final(self, name="gather", *extra, tags=None):
        out = self.root / name
        out.mkdir(exist_ok=True)
        prefix = ("gather", "--plan", self.plan, "--shards", self.shards) if name == "gather" else ()
        source = ("--read-tags", tags) if tags else ("--tagged-bam", self.bam)
        self.invoke(*prefix, "--bam", self.bam, *source, "--genome", self.genome,
                    "--gtf", self.gtf, "--sample", "test", "--threads", 4, "--output-dir", out / "tx",
                    "--output-bam", out / "tagged.bam", "--gene-assigns", out / "genes.tsv",
                    "--transcript-assigns", out / "transcripts.tsv", *extra)
        return out

    def mock_tools(self):
        # Keep the indexed BAM, DB, shard export, and global duplicate detection real.
        self.enterContext(patch.object(MOD, "tool_versions", return_value={"stringtie": "2.2.2"}))
        return self.enterContext(patch.object(MOD, "assemble"))

    def test_plan_preserves_original_numbers_and_rejects_unmapped_task(self):
        self.assertEqual(self.prepare(), [{"number": 0, "chrom": "chr2"},
                                          {"number": 2, "chrom": "chr1"},
                                          {"number": 3, "chrom": "chr4"}])
        self.mock_tools()
        with self.assertRaisesRegex(ValueError, "number"):
            self.chromosome(1)

    def test_one_private_fasta_index_is_shared_without_modifying_the_reference(self):
        # Simulate the separate read-only symlinks staged by Nextflow tasks.
        self.genome.with_suffix(".fa.fai").unlink()
        self.prepare("--genome", self.genome)
        index = self.plan / "reference.fa.fai"
        self.assertTrue(index.is_file())
        self.assertFalse((self.plan / "reference.fa").exists())
        assemble = self.mock_tools()

        def check_genome(bam, chrom, gtf, genome, directory, *args):
            self.assertTrue(genome.samefile(self.genome))
            self.assertEqual(Path(str(genome) + ".fai").read_bytes(), index.read_bytes())

        assemble.side_effect = check_genome
        with patch.object(MOD, "timed_run", side_effect=AssertionError("unexpected per-task faidx")):
            self.chromosome(0)
            self.chromosome(2)
        self.assertEqual(assemble.call_count, 2)
        self.assertFalse(self.genome.with_suffix(".fa.fai").exists())

    def test_staged_gzip_annotation_and_modified_gtf_rejection(self):
        self.gtf.write_bytes(gzip.compress(self.gtf.read_bytes()))
        self.prepare()
        self.mock_tools()
        (self.plan / "chrom_00002.gtf").write_text("truncated")
        with self.assertRaisesRegex(ValueError, "GTF"):
            self.chromosome(2)

    def test_inline_tags_and_saved_intermediates(self):
        self.mock_tools()
        for item in self.prepare():
            self.chromosome(item["number"], "--save-intermediate")
        tags = self.root / "tags.tsv"
        tags.write_text("\t".join(MOD.READ_TAG_COLUMNS) + "\nchr2-r3\tcell99\tGTA\tAA\tA\tA\tGTA\tGTA\n")
        out = self.final("gather", "--save-intermediate", tags=tags)
        self.assertEqual(len(list((out / "tx/intermediates").glob("chrom_*/reference.gtf"))), 3)
        self.assertFalse(list(self.shards.rglob("*.sqlite")))
        with pysam.AlignmentFile(out / "tagged.bam", "rb") as final:
            self.assertEqual([(r.query_name, r.get_tag("CB"), r.get_tag("UR")) for r in final],
                             [("chr2-r3", "cell99", "GTA")])

    def test_empty_plan_still_writes_outputs(self):
        self.write_bam(empty=True)
        self.assertEqual(self.prepare(), [])
        self.mock_tools()
        out = self.final()
        self.assertEqual((out / "genes.tsv").read_bytes(), b"")
        self.assertEqual(json.loads((out / "tx/assignment_summary.json").read_text()), {})
        self.assertEqual(gzip.decompress((out / "tx/test.transcriptome.fa.gz").read_bytes()), b"")
        with pysam.AlignmentFile(out / "tagged.bam", "rb") as final:
            self.assertTrue(final.has_index())
            self.assertEqual(list(final), [])

    def test_failed_task_has_no_shard_and_gather_rejects_missing_or_mismatched_shards(self):
        self.prepare()
        assemble = self.mock_tools()
        assemble.side_effect = RuntimeError("failure")
        with self.assertRaisesRegex(RuntimeError, "failure"):
            self.chromosome(0)
        self.assertEqual(list(self.shards.iterdir()), [])
        assemble.side_effect = None
        self.chromosome(0)
        with self.assertRaisesRegex(ValueError, "shard_00002"):
            self.final()
        self.chromosome(2)
        self.chromosome(3)
        with self.assertRaisesRegex(ValueError, "mismatch"):
            self.final("gather", "--mapq", "17")
        features = self.shards / "shard_00002/features.tsv.gz"
        features.write_bytes(b"truncated")
        with self.assertRaisesRegex(ValueError, "Checksum mismatch"):
            self.final()
        features.unlink()
        with self.assertRaisesRegex((FileNotFoundError, ValueError), "features.tsv.gz"):
            self.final()
        self.assertFalse((self.root / "gather/tagged.bam").exists())

    def test_duplicate_across_chromosomes_rejected_during_global_writeback(self):
        self.write_bam(duplicate=True)
        self.mock_tools()
        for item in self.prepare():
            self.chromosome(item["number"])
        with self.assertRaisesRegex(ValueError, "Duplicate primary read name"):
            self.final()
        self.assertFalse((self.root / "gather/tagged.bam").exists())

    @unittest.skipUnless(all(shutil.which(t) for t in TOOLS), "requires ONT assembly toolchain")
    def test_real_shards_match_original_including_empty_assembly(self):
        baseline = self.final("legacy")
        for item in reversed(self.prepare("--genome", self.genome)):
            self.chromosome(item["number"])
        self.assertFalse(list(self.shards.rglob("*.sqlite")))
        actual = self.final()
        for name in ("genes.tsv", "transcripts.tsv", "tx/assignment_summary.json", "tx/tool_versions.json"):
            self.assertEqual((actual / name).read_bytes(), (baseline / name).read_bytes(), name)
        self.assertIn("\tAssigned\t", (actual / "genes.tsv").read_text())
        self.assertIn("chr4-r0\tUnassigned_no_features", (actual / "genes.tsv").read_text())
        for name in ("tx/test.transcriptome.fa.gz", "tx/test.transcriptome.gtf.gz"):
            self.assertEqual(gzip.decompress((actual / name).read_bytes()),
                             gzip.decompress((baseline / name).read_bytes()), name)
        with pysam.AlignmentFile(actual / "tagged.bam") as got, pysam.AlignmentFile(baseline / "tagged.bam") as want:
            self.assertTrue(got.has_index())
            self.assertEqual([r.to_string() for r in got], [r.to_string() for r in want])


if __name__ == "__main__":
    unittest.main()
