"""Regression checks for user-supplied paths and temporary file ownership."""

import contextlib
import gzip
import io
import os
import stat
import tempfile
import unittest
import warnings
from pathlib import Path
from unittest.mock import patch
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from defusedxml.common import DTDForbidden

import args_parser
from scripts import (
    assign_transcripts,
    build_report,
    build_mixed_species_reference,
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
                             flora_io.output_path, generate_knee_plots.read_whitelist):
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

    def test_readers_use_open_local_files_and_close_on_early_exit(self):
        import pandas as pd
        data = self.root / "input.csv.gz"
        with gzip.open(data, "wt") as out:
            out.write("id\n1\n2\n")
        with patch.object(pd, "read_csv", wraps=pd.read_csv) as read:
            self.assertEqual(flora_io.read_csv(data)["id"].tolist(), [1, 2])
            self.assertTrue(read.call_args.args[0].closed)
            with contextlib.closing(flora_io.iter_csv(data, chunksize=1)) as chunks:
                self.assertEqual(next(chunks)["id"].tolist(), [1])
                handle = read.call_args.args[0]
                self.assertFalse(handle.closed)
            self.assertTrue(handle.closed)

    def test_input_replacement_is_rejected_before_parsing(self):
        target = self.root / "input.csv"
        other = self.root / "different.csv"
        target.write_text("id\n1\n")
        other.write_text("id\n2\n")
        direct_open = os.open

        def replace(name, flags, *args, **kwargs):
            other.replace(target)
            return direct_open(name, flags, *args, **kwargs)

        with patch.object(os, "open", side_effect=replace), patch.object(build_report.pd, "read_csv") as read:
            with self.assertRaisesRegex(ValueError, "Input changed"):
                flora_io.read_csv(target)
            read.assert_not_called()

    def test_output_rejects_hard_links_and_special_files_without_truncation(self):
        keep = self.root / "keep"
        keep.write_bytes(b"unchanged")
        linked, fifo = self.root / "linked", self.root / "fifo"
        os.link(keep, linked)
        os.mkfifo(fifo)
        for path in (linked, fifo):
            with self.subTest(path=path), self.assertRaises(ValueError):
                with flora_io.open_output(path):
                    self.fail("accepted non-private destination")
        self.assertEqual(keep.read_bytes(), b"unchanged")

    def test_replace_at_open_cannot_redirect_or_truncate_an_existing_file(self):
        keep = self.root / "keep"
        keep.write_bytes(b"unchanged")
        target = self.root / "result"
        direct_open = os.open

        def swap(name, flags, *args, **kwargs):
            if flags & os.O_WRONLY:
                target.unlink()
                target.symlink_to(keep)
            return direct_open(name, flags, *args, **kwargs)

        target.touch()
        with patch.object(os, "open", side_effect=swap), self.assertRaises((ValueError, OSError)):
            with flora_io.open_output(target):
                self.fail("followed replacement")
        self.assertTrue(target.is_symlink())
        self.assertEqual(keep.read_bytes(), b"unchanged")

    def test_writes_stay_in_open_directory_if_it_is_renamed(self):
        parent, moved, other = [self.root / name for name in ("parent", "moved", "other")]
        parent.mkdir()
        other.mkdir()
        direct_open = os.open

        def move(name, flags, *args, **kwargs):
            if flags & os.O_WRONLY:
                parent.rename(moved)
                parent.symlink_to(other)
            return direct_open(name, flags, *args, **kwargs)

        with patch.object(os, "open", side_effect=move):
            with flora_io.open_output(parent / "data", encoding="utf-8") as stream:
                stream.write("expected")
        self.assertFalse((other / "data").exists())
        self.assertEqual((moved / "data").read_text(), "expected")

    def test_csv_writer_preserves_compression_names_and_text(self):
        import pandas as pd
        frame = pd.DataFrame({"cell": ["甲", "a,b"], "count": [1, 2]})
        for ext in (".csv", ".csv.gz", ".csv.bz2", ".csv.xz", ".csv.zip", ".csv.tar.gz"):
            with self.subTest(ext=ext):
                path = self.root / ("cells" + ext)
                flora_io.write_csv(frame, path, index=False)
                pd.testing.assert_frame_equal(pd.read_csv(path), frame)
                if ext == ".csv.zip":
                    with ZipFile(path) as zf:
                        self.assertEqual(zf.namelist(), ["cells.csv"])
                if ext == ".csv.tar.gz":
                    self.assertEqual(path.read_bytes()[:2], b"\x1f\x8b")

    def test_chunked_csv_keeps_every_record_and_archive_member(self):
        import pandas as pd
        for ext in (".tsv", ".tsv.gz", ".tsv.zip"):
            with self.subTest(ext=ext), warnings.catch_warnings():
                # pandas appends a member of the same name for each ZIP chunk.
                warnings.filterwarnings("ignore", message="Duplicate name: .*", category=UserWarning)
                target = self.root / ("reads" + ext)
                target.write_bytes(b"old contents")
                with flora_io.open_chunk_output(target) as stream:
                    for value in ("first", "last"):
                        frame = pd.DataFrame({"value": [value]})
                        flora_io.write_csv_chunk(frame, stream, header=False, index=False, mode="a")
                if ext == ".tsv.zip":
                    with ZipFile(target) as zf:
                        self.assertEqual(zf.namelist(), ["reads.tsv", "reads.tsv"])
                        self.assertEqual([zf.read(i) for i in zf.infolist()], [b"first\n", b"last\n"])
                else:
                    data = flora_io.read_csv(target, header=None)
                    self.assertEqual(data[0].tolist(), ["first", "last"])

    def test_external_tools_skip_relative_and_world_writable_search_paths(self):
        unsafe = self.root / "unsafe"
        unsafe.mkdir()
        unsafe.chmod(0o777)
        safe = self.root / "safe"
        safe.mkdir()
        for folder in (safe, unsafe):
            (folder / "samtools").touch(mode=0o755)
        fasta = self.root / "-file with space.fa"
        fasta.touch()
        search = os.pathsep.join([".", "", str(unsafe), str(safe)])
        index = Path(str(fasta) + ".fai")

        fasta.write_text(">chr1\nACTG\n>chr2\nTG\n")
        with patch.dict(os.environ, PATH=search), patch("subprocess.run") as run:
            self.assertEqual(flora_io.tool_path("samtools"), str(safe / "samtools"))
            build_mixed_species_reference.run_samtools_faidx(fasta)
            run.assert_not_called()
            self.assertEqual(index.read_bytes(), b"chr1\t4\t6\t4\t5\nchr2\t2\t17\t2\t3\n")

    def test_faidx_preserves_skip_if_samtools_is_unavailable(self):
        genome = self.root / "genome.fa"
        genome.write_text(">one\nACTG\n")
        with patch.dict(os.environ, PATH=""), contextlib.redirect_stdout(io.StringIO()) as log:
            build_mixed_species_reference.run_samtools_faidx(genome)
        self.assertIn("skipped faidx", log.getvalue())
        self.assertFalse(Path(str(genome) + ".fai").exists())

    def test_faidx_does_not_follow_replaced_destination(self):
        genome = self.root / "genome.fa"
        genome.touch()
        keep = self.root / "keep"
        keep.write_bytes(b"unchanged")
        index = self.root / "genome.fa.fai"

        def swap(index_option, staged, source, **kwargs):
            self.assertEqual(index_option, "--fai-idx")
            Path(staged).write_bytes(b"test index")
            index.symlink_to(keep)

        with patch.object(flora_io, "tool_path", return_value="/usr/bin/samtools"), patch.object(
            build_mixed_species_reference.pysam, "faidx", side_effect=swap
        ), self.assertRaises(ValueError):
            build_mixed_species_reference.run_samtools_faidx(genome)
        self.assertTrue(index.is_symlink())
        self.assertEqual(keep.read_bytes(), b"unchanged")

    def test_failed_faidx_keeps_existing_index_and_removes_partial_file(self):
        genome = self.root / "genome.fa"
        genome.touch()
        index = self.root / "genome.fa.fai"
        index.write_bytes(b"previous")

        def fail(index_option, staged, source, **kwargs):
            Path(staged).write_bytes(b"partial")
            raise OSError("index failed")

        with patch.object(flora_io, "tool_path", return_value="/usr/bin/samtools"), patch.object(
            build_mixed_species_reference.pysam, "faidx", side_effect=fail
        ) as run, self.assertRaises(OSError):
            build_mixed_species_reference.run_samtools_faidx(genome)
        self.assertFalse(Path(run.call_args.args[1]).parent.exists())
        self.assertEqual(index.read_bytes(), b"previous")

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

    def _split_bam(self, records):
        import pysam

        path = self.root / "-reads with spaces.bam"
        with pysam.AlignmentFile(str(path), "wb", header={"SQ": [{"SN": "chr1", "LN": 2000}]}) as bam:
            for name, cigar, flag in records:
                read = pysam.AlignedSegment(bam.header)
                read.query_name = name
                read.reference_id = 0
                read.reference_start = 100
                read.flag = flag
                read.mapping_quality = 237
                read.cigarstring = cigar
                bam.write(read)
        return path

    def test_split_bam_matches_split_bed6_across_chunk_boundaries(self):
        # Expected blocks from bedtools 2.31.1 bamtobed -split.
        bam = self._split_bam([
            ("a", "1H2S5M2D5M2I3=3X1P2N4M1S", 0x40),
            ("b", "3N2M3N4N5M1N", 0x80 | 0x10 | 0x100),
            ("c", "4S", 0x800),
            ("ignored", "5M", 4),
        ])
        expected = [
            ("a/1", 100, 118, "+"), ("a/1", 120, 124, "+"),
            ("b/2", 100, 100, "-"), ("b/2", 103, 105, "-"), ("b/2", 108, 108, "-"),
            ("b/2", 112, 117, "-"), ("b/2", 118, 118, "-"), ("c", 100, 100, "+"),
        ]
        for size in (1, 3, 100):
            with self.subTest(chunk_size=size), patch.dict(os.environ, PATH=""):
                chunks = list(assign_transcripts.iter_bed_chunks(bam, size))
                rows = [row for frame in chunks for row in frame.itertuples(index=False)]
                self.assertEqual([(r.name, r.start, r.end, r.strand) for r in rows], expected)
                self.assertTrue(all(r.score == 237 and r.chrom == "chr1" for r in rows))
                self.assertEqual([r.block_index for r in rows], list(range(len(expected))))
                self.assertEqual(sum("b/2" in frame.name.values for frame in chunks), 1)

    def test_split_bam_keeps_empty_input_empty(self):
        self.assertEqual(list(assign_transcripts.iter_bed_chunks(self._split_bam([]), 2)), [])

    def test_split_bam_closes_checked_input_and_preserves_output_on_failure(self):
        from types import SimpleNamespace

        bam = self._split_bam([("ok", "4M", 0), ("bad", "1M2B1M", 0)])
        gtf = self.root / "tx.gtf"
        gtf.write_text('chr1\ttest\texon\t1\t320\t.\t+\t.\tgene_id "a"; transcript_id "b";\n')
        output = self.root / "previous.tsv"
        output.write_bytes(b"preserve")
        args = SimpleNamespace(bam=bam, gtf=gtf, output=output, chunk_size=1, mapq=0)
        open_input = flora_io.open_input
        checked = []

        def track(path, *args, **kwargs):
            handle = open_input(path, *args, **kwargs)
            if path == bam:
                checked.append(handle)
            return handle

        with patch.object(assign_transcripts, "init_logger"), patch.object(flora_io, "open_input", track):
            with self.assertRaisesRegex(ValueError, "CIGAR"):
                assign_transcripts.main(args)
            self.assertTrue(checked and all(handle.closed for handle in checked))
            self.assertEqual(output.read_bytes(), b"preserve")
            args.output = bam
            with self.assertRaisesRegex(ValueError, "input"):
                assign_transcripts.main(args)

    def test_split_bam_failure_without_usable_transcripts_preserves_output(self):
        from types import SimpleNamespace

        bam = self._split_bam([("bad", "1M2B1M", 0)])
        gtf = self.root / "tx.gtf"
        gtf.write_text('chr1\ttest\texon\t1\t320\t.\t+\t.\tgene_id "a";\n')
        output = self.root / "previous.tsv"
        output.write_bytes(b"preserve")
        args = SimpleNamespace(bam=bam, gtf=gtf, output=output, chunk_size=1, mapq=0)
        with patch.object(assign_transcripts, "init_logger"), self.assertRaisesRegex(ValueError, "CIGAR"):
            assign_transcripts.main(args)
        self.assertEqual(output.read_bytes(), b"preserve")

    def test_merge_failure_preserves_preexisting_files(self):
        output = self.root / "reads.bam"
        neighbour = self.root / "reads.merged.tmp.bam"
        neighbour.write_bytes(b"previous")
        with patch.object(cluster_umis_allbam.pysam, "merge", side_effect=OSError) as merge:
            with self.assertRaises(OSError):
                cluster_umis_allbam.merge_contig_bams(["contig.bam"], output)
        self.assertFalse(Path(merge.call_args.args[1]).parent.exists())
        self.assertEqual(neighbour.read_bytes(), b"previous")

    def test_workbook_barcodes_read_shared_strings_and_regular_cells(self):
        workbook = self.root / "barcodes.xlsx"
        namespace = flora_io.SPREADSHEET_NS
        with ZipFile(workbook, "w", compression=ZIP_DEFLATED) as archive:
            archive.writestr("xl/sharedStrings.xml",
                             f'<sst xmlns="{namespace}"><si><t>序列</t></si><si><t>ACGTACGTAC</t></si></sst>')
            archive.writestr("xl/worksheets/sheet1.xml",
                             f'<worksheet xmlns="{namespace}"><sheetData>'
                             '<row><c r="A1" t="s"><v>0</v></c></row>'
                             '<row><c r="A2" t="s"><v>1</v></c></row>'
                             '<row><c r="A3"><v>TTGCATGCAT</v></c></row>'
                             '</sheetData></worksheet>')
        self.assertEqual(generate_26bp_whitelists.read_10bp_barcodes(workbook),
                         ["ACGTACGTAC", "TTGCATGCAT"])

    def test_knee_whitelist_preserves_plain_gzip_and_nested_zip_results(self):
        data = b" ACGTAA\r\n\nNcat\r\nACGTAA\n"
        plain, gz, archive = (self.root / name for name in ("codes.txt", "codes.gz", "codes.zip"))
        plain.write_bytes(data)
        gz.write_bytes(gzip.compress(data))
        with ZipFile(archive, "w", compression=ZIP_DEFLATED) as zf:
            zf.writestr("./子目录 with spaces/list.txt", data)
        for path in (plain, gz, archive):
            with self.subTest(path=path):
                self.assertEqual(generate_knee_plots.read_whitelist(path, False), {"ACGTAA", "Ncat"})
                self.assertEqual(generate_knee_plots.read_whitelist(path), {"TTACGT", "atgN"})
        self.assertEqual(set(self.root.iterdir()), {plain, gz, archive})

    def test_knee_zip_requires_exactly_one_regular_member_before_reading(self):
        archive = self.root / "codes.zip"
        link = ZipInfo("alias.txt")
        link.create_system = 3
        link.external_attr = (stat.S_IFLNK | 0o777) << 16
        fifo = ZipInfo("fifo.txt")
        fifo.create_system = 3
        fifo.external_attr = (stat.S_IFIFO | 0o600) << 16
        directory = ZipInfo("directory")
        directory.create_system = 0
        directory.external_attr = 0x10
        for members in ((), ("first", "second"), ("a/",), (directory,), (link,), (fifo,),
                        ("/absolute",), ("a/../list",), ("a\\list",), ("C:/list",),
                        ("a/list:other",), ("a/b\nlist",), ("folder/.",)):
            with self.subTest(members=members):
                with ZipFile(archive, "w") as zf:
                    for member in members:
                        zf.writestr(member, b"ACGT\n")
                with patch.object(ZipFile, "open", side_effect=AssertionError("unexpected read")):
                    with self.assertRaises(ValueError):
                        generate_knee_plots.read_whitelist(archive)

    def test_knee_zip_rejects_truncated_member_names(self):
        archive = self.root / "codes.zip"
        with ZipFile(archive, "w") as zf:
            zf.writestr("list.txt", b"ACGT\n")
        # ZipInfo.filename silently drops everything after a NUL in the header.
        archive.write_bytes(archive.read_bytes().replace(b"list.txt", b"list\x00txt"))
        with self.assertRaises(ValueError):
            generate_knee_plots.read_whitelist(archive)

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
