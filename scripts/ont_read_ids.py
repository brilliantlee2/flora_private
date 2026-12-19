"""Exact, disk-partitioned duplicate checking for primary ONT read names."""

import hashlib
import sqlite3
import struct
import tempfile
import zlib
from contextlib import ExitStack
from pathlib import Path
from typing import Iterable

_BUCKETS = 256
_BUFFER = 64 * 1024
_MAX_ROWS = 1_000_000
_MAX_BYTES = 64 * 1024 * 1024
_BLOCK = struct.Struct("<I")
_RECORD = struct.Struct("<QH")  # global input position, byte length of the full name


class _Bucket:
    def __init__(self, path):
        self.path = path
        self.pending = bytearray()
        self.digest = hashlib.sha256()
        self.rows = 0
        self.size = 0

    def flush(self):
        if not self.pending:
            return
        # Open one file per flush, not one descriptor per partition.
        header = _BLOCK.pack(len(self.pending))
        with self.path.open("ab") as dest:
            dest.write(header)
            dest.write(self.pending)
        self.digest.update(header)
        self.digest.update(self.pending)
        self.size += len(header) + len(self.pending)
        self.pending.clear()

    def records(self):
        corrupt = f"Corrupt or truncated read ID partition: {self.path}"
        digest = hashlib.sha256()
        with self.path.open("rb") as source:
            while header := source.read(_BLOCK.size):
                if len(header) != _BLOCK.size:
                    raise ValueError(corrupt)
                size, = _BLOCK.unpack(header)
                if not 0 < size <= _BUFFER + _RECORD.size + 65535:
                    raise ValueError(corrupt)
                block = source.read(size)
                if len(block) != size:
                    raise ValueError(corrupt)
                digest.update(header)
                digest.update(block)
                offset = 0
                while offset < size:
                    if offset + _RECORD.size > size:
                        raise ValueError(corrupt)
                    pos, length = _RECORD.unpack_from(block, offset)
                    offset += _RECORD.size
                    if offset + length > size:
                        raise ValueError(corrupt)
                    yield pos, block[offset:offset + length]
                    offset += length
        if digest.digest() != self.digest.digest():
            raise ValueError(corrupt)

    def first_duplicate(self):
        self.flush()
        if self.path.stat().st_size != self.size:
            raise ValueError(f"Corrupt or truncated read ID partition: {self.path}")
        first = None
        seen = set()
        with ExitStack() as stack:
            # Even adversarial CRC collisions must neither lose IDs nor grow the set.
            db = None
            if self.rows > _MAX_ROWS or self.size > _MAX_BYTES:
                index = self.path.with_suffix(".sqlite")
                db = sqlite3.connect(index)
                stack.callback(index.unlink)
                stack.callback(db.close)
                db.execute("PRAGMA cache_size=-8192")
                db.execute("PRAGMA journal_mode=OFF")
                db.execute("PRAGMA synchronous=OFF")
                db.execute("CREATE TABLE ids(name BLOB PRIMARY KEY) WITHOUT ROWID")
            for pos, raw in self.records():
                if first is not None:
                    continue  # still validate the entire partition
                if db is not None:
                    duplicate = not db.execute("INSERT OR IGNORE INTO ids VALUES (?)", (raw,)).rowcount
                else:
                    duplicate = raw in seen
                    seen.add(raw)
                if duplicate:
                    first = (pos, raw)
        return first


class PartitionedReadIds:
    """Use in a with block. Call finish() once after adding all primary IDs."""

    def __init__(self, root: Path):
        self.root = root
        self._active = False

    def __enter__(self):
        self._scratch = tempfile.TemporaryDirectory(prefix="read-ids-", dir=self.root)
        directory = Path(self._scratch.name)
        self._buckets = [_Bucket(directory / f"{i}.bin") for i in range(_BUCKETS)]
        self._position = 0
        self._active = True
        return self

    def __exit__(self, *exc):
        self._active = False
        self._buckets.clear()
        self._scratch.cleanup()

    def add(self, names: Iterable[str]):
        if not self._active:
            raise RuntimeError("Read ID checker is not active")
        for name in names:
            raw = name.encode()
            bucket = self._buckets[zlib.crc32(raw) % _BUCKETS]
            bucket.pending.extend(_RECORD.pack(self._position, len(raw)))
            bucket.pending.extend(raw)
            bucket.rows += 1
            self._position += 1
            if len(bucket.pending) >= _BUFFER:
                bucket.flush()

    def finish(self):
        if not self._active:
            raise RuntimeError("Read ID checker is not active")
        self._active = False
        first = None
        for bucket in self._buckets:
            if bucket.rows:
                duplicate = bucket.first_duplicate()
                bucket.path.unlink()
                if duplicate is not None and (first is None or duplicate < first):
                    first = duplicate
        if first is not None:
            name = first[1].decode()
            raise ValueError(f"Duplicate primary read name: {name}; input FASTQ read IDs must be unique")
