"""Duplicate ordering, bounded spill and integrity checks for ONT primary read IDs."""
import importlib.util
import sqlite3
import tempfile
import unittest
import zlib
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("ont_read_ids", ROOT / "scripts/ont_read_ids.py")
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


class ReadIdTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.addCleanup(lambda: self.assertEqual(list(self.root.iterdir()), []))

    def assert_duplicate(self, checker, expected):
        with self.assertRaises(ValueError) as error:
            checker.finish()
        self.assertEqual(str(error.exception),
                         f"Duplicate primary read name: {expected}; input FASTQ read IDs must be unique")

    def test_empty_stream_and_binary_framing(self):
        with MOD.PartitionedReadIds(self.root) as checker:
            checker.add([])
            checker.finish()
        with MOD.PartitionedReadIds(self.root) as checker:
            checker.add(["", "x\ny", "\0", "ñ", "x", "y", "a" * 254])
            checker.finish()
            with self.assertRaises(RuntimeError):
                checker.add(["more"])

    def test_earliest_second_occurrence_across_batches_and_partitions(self):
        low, high = sorted(["alpha", "beta"], key=lambda s: zlib.crc32(s.encode()) % MOD._BUCKETS)
        with MOD.PartitionedReadIds(self.root) as checker:
            checker.add([low, high])
            checker.add(f"other_{i}" for i in range(20001))
            checker.add([high, low, high])
            self.assert_duplicate(checker, high)

    def test_crc_collision_is_not_a_duplicate(self):
        self.assertEqual(zlib.crc32(b"plumless"), zlib.crc32(b"buckeroo"))
        with MOD.PartitionedReadIds(self.root) as checker:
            checker.add(["plumless", "buckeroo", "buckeroo", "plumless"])
            self.assert_duplicate(checker, "buckeroo")

    def test_skew_falls_back_to_exact_disk_check(self):
        for limit in ("_MAX_ROWS", "_MAX_BYTES"):
            with self.subTest(limit=limit), patch.object(MOD, "_BUCKETS", 1), \
                    patch.object(MOD, limit, 64), patch.object(MOD, "_BUFFER", 128), \
                    patch.object(MOD.sqlite3, "connect", wraps=sqlite3.connect) as connect:
                with MOD.PartitionedReadIds(self.root) as checker:
                    checker.add(f"common-{i}" for i in range(2000))
                    checker.add(["common-111", "common-1"])
                    self.assert_duplicate(checker, "common-111")
                    connect.assert_called_once()
                    self.assertFalse(any(p.is_file() for p in self.root.rglob("*")))

    def test_corruption_even_after_a_duplicate_is_not_silently_accepted(self):
        for damage in ("truncate", "drop_block", "flip_byte", "invalid_length"):
            with self.subTest(damage=damage), patch.object(MOD, "_BUCKETS", 1), patch.object(MOD, "_BUFFER", 1):
                with MOD.PartitionedReadIds(self.root) as checker:
                    checker.add(["first", "first"])
                    path, = self.root.rglob("*.bin")
                    before = path.read_bytes()
                    checker.add(["last"])
                    data = path.read_bytes()
                    broken = {
                        "truncate": data[:-1],
                        "drop_block": before,
                        "flip_byte": data[:-1] + b"x",
                        "invalid_length": b"\xff" * 4 + data[4:],
                    }
                    path.write_bytes(broken[damage])
                    with self.assertRaisesRegex(ValueError, "Corrupt or truncated"):
                        checker.finish()

    def test_exception_during_ingest_cleans_up(self):
        with self.assertRaisesRegex(OSError, "interrupted"), patch.object(MOD, "_BUFFER", 1):
            with MOD.PartitionedReadIds(self.root) as checker:
                checker.add(["one"])
                self.assertTrue(list(self.root.rglob("*.bin")))
                raise OSError("interrupted")


if __name__ == "__main__":
    unittest.main()
