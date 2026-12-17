"""Regression checks for user-supplied paths and temporary file ownership."""

import contextlib
import gzip
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

from defusedxml.common import DTDForbidden

import args_parser
from scripts import (
    assign_transcripts,
    build_report,
    cluster_umis_allbam,
    flora_io,
    generate_26bp_whitelists,
    generate_knee_plots,
    prepare_read_tags,
    rna_cluster_analysis,
)


class LocalIOTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def test_remote_or_compound_paths_never_reach_the_reader(self):
        for text in ("https://host/data.csv", "s3://bucket/data", "file:/data",
                     "data:text/csv,value", "zip::https://host/file", "//host/share",
                     "data.bam##idx##other", "abc\x00def", "abc\ndef"):
            with self.subTest(path=text), patch.object(build_report.pd, "read_csv") as reader:
                for read in (build_report.read_tsv, prepare_read_tags.read_table,
                             flora_io.output_path):
                    with self.assertRaises(ValueError):
                        read(text)
                reader.assert_not_called()

    def test_relative_compressed_and_linked_local_input_keep_compression(self):
        directory = self.root / "子目录 with spaces"
        directory.mkdir()
        data = self.root / "input"
        with gzip.open(data, "wt") as out:
            out.write("read_id,cell_id\nr1,c1\n")
        link = self.root / "linked file.csv.gz"
        link.symlink_to(data)
        table = prepare_read_tags.read_table(directory / ".." / link.name)
        self.assertEqual(table.to_dict("records"), [{"read_id": "r1", "cell_id": "c1"}])
        with self.assertRaises(ValueError):
            flora_io.output_path(link)

    def test_derived_names_and_output_links_cannot_escape(self):
        for name in ("", ".", "..", "../other", "/absolute", "a/b", "a\\b", "a\nb"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                flora_io.output_subdirectory(self.root, name)
        self.assertEqual(flora_io.filename("样本 A.1"), "样本 A.1")
        (self.root / "output").symlink_to(self.root.parent)
        with self.assertRaises(ValueError):
            flora_io.output_subdirectory(self.root, "output")
        dangling = self.root / "broken"
        dangling.symlink_to(self.root / "missing")
        with self.assertRaises(ValueError):
            rna_cluster_analysis.write_records_atomic([], dangling)
        self.assertTrue(dangling.is_symlink())

    def test_cli_preserves_explicit_paths_without_dumping_arguments(self):
        reads = self.root / "private.fastq"
        reads.touch()
        whitelist = self.root / "list.txt"
        whitelist.touch()
        output = self.root / "out"
        override = self.root / "explicit.tsv"
        with contextlib.redirect_stdout(io.StringIO()) as log:
            args = args_parser.set_parser([
                str(reads), "--full-bc-whitelist-3p", str(whitelist),
                "--full-bc-whitelist-5p", str(whitelist), "--out_dir", str(output),
                "--read_assigned_out", str(override), "--pair_counts_out", "../keep.csv",
            ])
        self.assertEqual(args.read_assigned_out, str(override))
        self.assertEqual(args.pair_counts_out, str(output / "keep.csv"))
        self.assertNotIn(str(self.root), log.getvalue())

    def test_atomic_failure_keeps_the_old_output_and_removes_scratch(self):
        output = self.root / "cluster.tsv"
        output.write_text("previous\n")
        with patch.object(Path, "replace", side_effect=OSError("write failure")):
            with self.assertRaises(OSError):
                rna_cluster_analysis.write_records_atomic([], output)
        self.assertEqual(output.read_text(), "previous\n")
        self.assertEqual(list(self.root.iterdir()), [output])

    def test_bedtools_errors_clean_up_and_bam_path_is_one_argument(self):
        bam = self.root / "-reads with spaces.bam"
        bam.touch()
        with patch.object(assign_transcripts.subprocess, "run", side_effect=OSError) as runner:
            with self.assertRaises(OSError):
                with assign_transcripts.bam_to_split_bed(bam):
                    self.fail("failed conversion returned a BED path")
        self.assertEqual(runner.call_args.args[0], ["bedtools", "bamtobed", "-split", "-i", str(bam)])
        self.assertFalse(Path(runner.call_args.kwargs["stdout"].name).exists())

    def test_merge_failure_preserves_preexisting_files(self):
        output = self.root / "reads.bam"
        neighbour = self.root / "reads.merged.tmp.bam"
        neighbour.write_bytes(b"previous")
        with patch.object(cluster_umis_allbam.pysam, "merge", side_effect=OSError) as merge:
            with self.assertRaises(OSError):
                cluster_umis_allbam.merge_contig_bams(["contig.bam"], output)
        self.assertFalse(Path(merge.call_args.args[1]).parent.exists())
        self.assertEqual(neighbour.read_bytes(), b"previous")

    def test_reject_unsafe_archive_names_and_xml_declarations(self):
        archive = self.root / "codes.zip"
        with ZipFile(archive, "w") as zf:
            zf.writestr("../codes.txt", "ACGTACGTAC")
        with self.assertRaises(ValueError):
            generate_knee_plots.read_whitelist(archive)
        for part in ("xl/worksheets/sheet1.xml", "xl/sharedStrings.xml"):
            with self.subTest(part=part):
                xlsx = self.root / "codes.xlsx"
                with ZipFile(xlsx, "w") as zf:
                    zf.writestr(part, "<!DOCTYPE x><x/>")
                with self.assertRaises(DTDForbidden):
                    generate_26bp_whitelists.read_10bp_barcodes(xlsx)
