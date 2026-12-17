"""Offline contracts and compiled candidate-index regressions; no runtime wiring."""

import contextlib
import io
import os
from pathlib import Path
import shutil
import tempfile
import unittest

if __package__:
    from .stringtie_harness import PACKAGE, compile_test, load_builder as builder, run_lookup
else:
    from stringtie_harness import PACKAGE, compile_test, load_builder as builder, run_lookup

ROOT = PACKAGE.parents[1]


class BuilderTests(unittest.TestCase):
    def test_optional_builder_exists(self):
        self.assertTrue((PACKAGE / "build.py").is_file(), "missing opt-in source-pinned builder")

    def test_same_binary_linear_control_is_explicit(self):
        self.assertIn("STRINGTIE_INPUT_LOOKUP", (PACKAGE / "same_start_index.h").read_text())
        self.assertIn("StringTieSameStartIndex::enabled()", builder().NEW_LOOP)

    def test_build_root_cannot_be_inside_repository(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as error:
            builder().main(["--build-root", str(ROOT / "build-stringtie-test-never-created"), "--prepare-only"])
        self.assertEqual(error.exception.code, 2)
        self.assertFalse((ROOT / "build-stringtie-test-never-created").exists())

    def test_build_flags_keep_environment_prefixes(self):
        mod = builder()
        flags = mod.toolchain.build_flags({"CPPFLAGS": "-I/conda/include", "CFLAGS": "-O2 -fPIC",
                                           "CXXFLAGS": "-O3 -fPIC", "LDFLAGS": "-L/conda/lib -Wl,-rpath,/conda/lib"})
        self.assertIn("-I/conda/include", flags["cppflags"])
        self.assertIn("-O2 -fPIC", flags["cflags"])
        self.assertIn("-O3 -fPIC", flags["cxxflags"])
        self.assertIn("-L/conda/lib", flags["ldflags"])

    def test_bad_archive_is_rejected_before_extraction(self):
        mod = builder()
        with tempfile.TemporaryDirectory() as tmp:
            archive = Path(tmp) / "bad.tar.gz"
            archive.write_bytes(b"not an upstream archive")
            destination = Path(tmp) / "source"
            with self.assertRaisesRegex(ValueError, "SHA256"):
                mod.extract_verified(archive, destination, mod.STRINGTIE)
            self.assertFalse(destination.exists())

    def test_source_patch_is_exact_and_refuses_drift(self):
        archive = os.environ.get("STRINGTIE_INPUT_ARCHIVE")
        if not archive:
            self.skipTest("set STRINGTIE_INPUT_ARCHIVE for pinned-source checks")
        mod = builder()
        with tempfile.TemporaryDirectory() as tmp:
            source = mod.extract_verified(Path(archive), Path(tmp) / "source", mod.STRINGTIE)
            cpp = (source / "rlink.cpp").read_text()
            mod.apply_accelerator(source)
            patched = (source / "rlink.cpp").read_text()
            self.assertIn("bdata.same_start_candidates.find", patched)
            # Everything before and after the candidate enumeration stays byte-identical.
            self.assertEqual(cpp.split("\tif(!mergeMode) while(")[0], patched.split("\tif(!mergeMode) {")[0])
            self.assertEqual(cpp.split("\telse if((alndata.tinfo->cov")[1], patched.split("\telse if((alndata.tinfo->cov")[1])
            self.assertIn("match=exonmatch(readlist[n]->segs,brec.exons);", patched)
            self.assertIn("match=deljuncmatch(readlist[n],brec.juncsdel);", patched)
            header = (source / "rlink.h").read_text()
            self.assertEqual(header.count("same_start_candidates.clear();"), 2)
            with self.assertRaisesRegex(ValueError, "SHA256"):
                mod.apply_accelerator(source)

    def test_compiled_index_preserves_reverse_predicate_and_lifecycle(self):
        compiler = os.environ.get("CXX", "c++")
        if not shutil.which(compiler):
            self.skipTest("C++11 compiler unavailable")
        with tempfile.TemporaryDirectory() as tmp:
            exe = compile_test(Path(tmp), "index")
            self.assertTrue(exe.is_file() and not exe.is_symlink())
            result = run_lookup(exe, "indexed")
            self.assertIn(b"candidate regressions passed", result.stdout)


if __name__ == "__main__":
    unittest.main()
