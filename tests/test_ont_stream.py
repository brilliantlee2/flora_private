"""Streamed chromosome writeback must reproduce the standalone ONT writer."""

from copy import copy
import gzip
import json
import shutil
import unittest
from unittest.mock import patch

import pysam

if __package__:
    from . import test_ont_shards as shards
else:
    import test_ont_shards as shards


STREAM = ("--writeback", "stream")
with_tools = unittest.skipUnless(all(shutil.which(tool) for tool in shards.TOOLS),
                                 "requires ONT assembly toolchain")


class StreamTests(unittest.TestCase):
    def setUp(self):
        self.f = shards.ShardTests()
        self.addCleanup(self.f.doCleanups)
        self.f.setUp()
        self.enterContext(patch.object(shards.MOD, "BATCH_SIZE", 4))

    def scatter(self):
        for item in reversed(self.f.prepare("--genome", self.f.genome)):
            self.f.chromosome(item["number"], *STREAM)

    def check_parity(self, legacy, stream):
        for name in ("genes.tsv", "transcripts.tsv", "tx/assignment_summary.json", "tx/tool_versions.json"):
            self.assertEqual((legacy / name).read_bytes(), (stream / name).read_bytes(), name)
        for name in ("tx/test.transcriptome.fa.gz", "tx/test.transcriptome.gtf.gz"):
            self.assertEqual(gzip.decompress((legacy / name).read_bytes()),
                             gzip.decompress((stream / name).read_bytes()), name)
        with pysam.AlignmentFile(legacy / "tagged.bam") as old, pysam.AlignmentFile(stream / "tagged.bam") as new:
            self.assertTrue(new.check_index())
            self.assertEqual([r.to_string() for r in old], [r.to_string() for r in new])

    def finish(self, name, tagged, stream=False):
        out = self.f.root / name
        out.mkdir()
        prefix = ("gather", "--plan", self.f.plan, "--shards", self.f.shards, *STREAM) if stream else ()
        self.f.invoke(*prefix, "--bam", self.f.bam, "--tagged-bam", tagged,
                      "--genome", self.f.genome, "--gtf", self.f.gtf, "--threads", 4, "--sample", "test",
                      "--output-dir", out / "tx", "--output-bam", out / "tagged.bam",
                      "--gene-assigns", out / "genes.tsv", "--transcript-assigns", out / "transcripts.tsv")
        return out

    def subset(self, name, rows):
        path = self.f.root / name
        with pysam.AlignmentFile(self.f.bam) as source, pysam.AlignmentFile(path, "wb", template=source) as out:
            for record in rows:
                out.write(record)
        pysam.index(str(path))
        return path

    @with_tools
    def test_ordered_subset_crosses_batches_with_missing_candidates(self):
        f = self.f
        with pysam.AlignmentFile(f.bam) as source:
            rows = list(source)
        # Reverse the tie order on chr1. Leave gaps at the start, middle, and end of the tagged subset.
        rows[:10] = reversed(rows[:10])
        rows[7].mapping_quality = 1
        rows[15].query_sequence = "N" * 700
        rows[15].set_tag("XS", None)
        supplementary = copy(rows[1])
        supplementary.flag = 2048
        rows.insert(2, supplementary)
        # chr3 has no annotation. chr4 has annotation but no assembled transcripts.
        f.gtf.write_text(f.gtf.read_text().replace("chr3", "decoy"))
        no_annotation = copy(rows[-1])
        no_annotation.reference_name = "chr3"
        no_annotation.query_name = "no-annotation"
        rows.insert(-1, no_annotation)
        f.bam = self.subset("aligned.bam", rows)
        subset = self.subset("cb.bam", [r for r in rows if not r.query_name.endswith(("-r9", "-r3", "-r1"))])
        legacy = self.finish("original", subset)
        self.scatter()
        # A skipped or unmapped transcript candidate still needs a placeholder in BAM order.
        for number, chrom in ((2, "chr1"), (0, "chr2")):
            with gzip.open(f.shards / f"shard_{number:05d}/features.tsv.gz", "rt") as features:
                self.assertEqual([line.split("\t", 1)[0] for line in features],
                                 [r.query_name for r in rows if r.reference_name == chrom and not r.is_supplementary])
        # Even when the file is read in many batches, the stream gather needs
        # neither the global counted_reads DB nor a rebuilt chromosome index.
        with patch.object(shards.MOD, "open_scratch_database",
                          side_effect=AssertionError("unexpected scratch index")):
            stream = self.finish("stream", subset, stream=True)
        self.check_parity(legacy, stream)
        genes = (stream / "genes.tsv").read_text()
        self.assertTrue(genes.startswith("chr1-r8\tAssigned"))
        self.assertIn("chr1-r2\tUnassigned_mapq", genes)
        for name in ("chr2-r5", "no-annotation", "chr4-r0"):
            self.assertIn(f"{name}\tUnassigned_no_features", genes)

    @with_tools
    def test_inline_tags_skip_entire_batches_and_keep_first_valid_tag(self):
        f = self.f
        tags = f.root / "tags.tsv"
        tags.write_text("\t".join(shards.MOD.READ_TAG_COLUMNS) + "\n" +
                        "".join(f"{read}\t{cell}\tGTA\tAA\tA\tA\tGTA\tGTA\n"
                                for read, cell in [("chr2-r3", ""), ("chr2-r3", "first"),
                                                   ("chr2-r3", "ignored"), ("chr1-r8", "other")]))
        legacy = f.final("legacy", tags=tags)
        self.scatter()
        stream = f.final("gather", *STREAM, tags=tags)
        self.check_parity(legacy, stream)
        with pysam.AlignmentFile(stream / "tagged.bam") as bam:
            self.assertEqual([(r.query_name, r.get_tag("CB")) for r in bam],
                             [("chr1-r8", "other"), ("chr2-r3", "first")])

    @with_tools
    def test_out_of_order_or_foreign_pretagged_read_rejected(self):
        self.scatter()
        with pysam.AlignmentFile(self.f.bam) as source:
            rows = list(source)
        foreign = copy(rows[0])
        foreign.query_name = "absent"
        for name, records in (("reordered", [rows[3], rows[1]]), ("foreign", [foreign])):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "order mismatch"):
                self.finish(name, self.subset(name + ".bam", records), stream=True)
            self.assertEqual(list((self.f.root / name).iterdir()), [])

    def test_mixed_formats_cannot_be_gathered(self):
        self.f.mock_tools()
        for item in self.f.prepare():
            self.f.chromosome(item["number"], *(STREAM if item["number"] else ()))
        for flags in (STREAM, ()):
            with self.subTest(flags=flags), self.assertRaisesRegex(ValueError, "mismatch.*shard_"):
                self.f.final("gather", *flags)
            self.assertEqual(list((self.f.root / "gather").iterdir()), [])

    def test_duplicate_primary_across_chromosomes_fails_before_publication(self):
        self.f.write_bam(duplicate=True)
        self.f.mock_tools()
        self.scatter()
        with self.assertRaisesRegex(ValueError, "Duplicate primary read name: r0"):
            self.f.final("gather", *STREAM)
        self.assertEqual(list((self.f.root / "gather").iterdir()), [])

    @with_tools
    def test_same_chromosome_duplicate_survives_remapping_until_global_check(self):
        f = self.f
        with pysam.AlignmentFile(f.bam) as source:
            rows = list(source)
        rows[8].query_name = rows[3].query_name
        rows[8].mapping_quality = 1
        f.bam = self.subset("duplicate.bam", rows)
        self.scatter()
        with self.assertRaisesRegex(ValueError, "Duplicate primary read name: chr1-r3"):
            f.final("gather", *STREAM)
        self.assertEqual(list((f.root / "gather").iterdir()), [])

    def test_legacy_shards_keep_the_original_signature(self):
        # No writeback field existed before the streaming format was added.
        self.f.mock_tools()
        for item in self.f.prepare():
            self.f.chromosome(item["number"])
        for path in self.f.shards.glob("*/complete.json"):
            self.assertNotIn("writeback", json.loads(path.read_text())["signature"])
        self.assertTrue((self.f.final() / "tagged.bam").is_file())

    def test_inline_filter_precedes_duplicate_check(self):
        f = self.f
        f.write_bam(duplicate=True)
        f.mock_tools()
        tags = f.root / "tags.tsv"
        tags.write_text("\t".join(shards.MOD.READ_TAG_COLUMNS) + "\nr0\t\tGTA\tAA\tA\tA\tGTA\tGTA\n")
        self.scatter()
        stream = f.final("gather", *STREAM, tags=tags)
        self.check_parity(f.final("legacy", tags=tags), stream)
        self.assertEqual((stream / "genes.tsv").read_bytes(), b"")

    def test_chromosomes_with_empty_assemblies_keep_unassigned_reads(self):
        self.f.mock_tools()
        legacy = self.f.final("legacy")
        self.scatter()
        stream = self.f.final("gather", *STREAM)
        self.check_parity(legacy, stream)
        self.assertEqual((stream / "genes.tsv").read_text().count("Unassigned_no_features"), 21)

    def test_empty_plan(self):
        self.f.write_bam(empty=True)
        self.f.mock_tools()
        self.scatter()
        self.assertFalse(list(self.f.shards.iterdir()))
        self.check_parity(self.f.final("legacy"), self.f.final("gather", *STREAM))


if __name__ == "__main__":
    unittest.main()
