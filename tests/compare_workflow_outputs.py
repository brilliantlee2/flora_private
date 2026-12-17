#!/usr/bin/env python3
"""Strictly compare workflow output trees against frozen legacy oracles."""

from __future__ import annotations

import argparse
from contextlib import contextmanager, ExitStack
import csv
import gzip
import hashlib
import json
import math
import os
import re
import stat
import tempfile
from pathlib import Path, PurePosixPath


CLASSIFICATIONS = {
    "byte_exact",
    "parsed_exact",
    "numeric_tolerance",
    "canonicalized_html_log",
    "intentionally_absent",
}
REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
ELAPSED_PATTERNS = (
    re.compile(r"(?<=elapsed: )\d+(?:\.\d+)?s"),
    re.compile(r"(?<=Total elapsed: )\d+(?:\.\d+)?s"),
    re.compile(r"(?<=\[Flora\] Total elapsed: )\d+(?:\.\d+)?s"),
)


class ComparisonError(AssertionError):
    pass


def _relative_path(value: str) -> PurePosixPath:
    if not isinstance(value, str) or not value:
        raise ComparisonError("artifact path must be a non-empty string")
    path = PurePosixPath(value)
    if not path.parts or path.is_absolute() or ".." in path.parts or "\0" in value:
        raise ComparisonError(f"path traversal is forbidden: {value!r}")
    return path


_DIRECTORY = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW
_READ = os.O_RDONLY | os.O_NONBLOCK | os.O_NOFOLLOW


@contextmanager
def _tree(root: Path):
    alias = Path(root).absolute()
    root = alias.resolve()
    if root == root.parent:
        raise ComparisonError(f"invalid comparison directory: {root}")
    try:
        directory = os.open(root, _DIRECTORY)
        try:
            yield _Tree(root, alias, directory)
        finally:
            os.close(directory)
    except OSError as error:
        raise ComparisonError(f"unable to read comparison tree: {error}") from error


class _Tree:
    """Open only inventoried regular files within a pinned directory."""

    def __init__(self, root: Path, alias: Path, directory: int):
        self.root = root
        self.alias = alias
        self.directories = set()
        self.directory = directory
        self.files = {}
        self.links = {}
        self._scan(directory, PurePosixPath())
        self.targets = {name: self._link_target(name) for name in self.links}

    def _scan(self, directory, parent):
        with os.scandir(directory) as entries:
            for entry in entries:
                path = parent / entry.name
                name = path.as_posix()
                info = entry.stat(follow_symlinks=False)
                if stat.S_ISDIR(info.st_mode):
                    self.directories.add(name)
                    child = os.open(entry.name, _DIRECTORY, dir_fd=directory)
                    try:
                        self._scan(child, path)
                    finally:
                        os.close(child)
                elif stat.S_ISLNK(info.st_mode):
                    # Preserve './' and other spelling in the frozen link digest.
                    self.links[name] = os.readlink(entry.name, dir_fd=directory)
                elif stat.S_ISREG(info.st_mode):
                    self.files[name] = info
                else:
                    raise ComparisonError(f"artifact must be a regular file: {name}")

    def _link_target(self, name):
        # Resolve only against inventoried link text, including absolute links
        # into the same tree. Never consult the filesystem outside this root.
        pending = list(reversed(PurePosixPath(name).parts))
        parts = []
        hops = 0
        while pending:
            part = pending.pop()
            if part == "..":
                if not parts:
                    raise ComparisonError(f"symlink escapes comparison root: {name}")
                parts.pop()
                continue
            parts.append(part)
            target = self.links.get("/".join(parts))
            if target is None:
                continue
            hops += 1
            if hops > 40:
                raise ComparisonError(f"too many symlink levels: {name}")
            parts.pop()
            target = PurePosixPath(target)
            if target.is_absolute():
                # A caller may use an alias for the trusted root, e.g. /var on macOS.
                prefix = self.root if target.is_relative_to(self.root) else self.alias
                if not target.is_relative_to(prefix):
                    raise ComparisonError(f"symlink escapes comparison root: {name}")
                target = target.relative_to(prefix)
                parts.clear()
            pending.extend(reversed(target.parts))
        return "/".join(parts)

    @contextmanager
    def open(self, name):
        if name not in self.files:
            raise ComparisonError(f"expected an inventoried regular file: {name}")
        relative = _relative_path(name)
        with ExitStack() as stack:
            directory = self.directory
            for part in relative.parts[:-1]:
                directory = os.open(part, _DIRECTORY, dir_fd=directory)
                stack.callback(os.close, directory)
            fd = os.open(relative.name, _READ, dir_fd=directory)
            stream = stack.enter_context(os.fdopen(fd, "rb"))
            if not os.path.samestat(self.files[name], os.fstat(fd)):
                raise ComparisonError(f"artifact replaced: {name}")
            yield stream

    def paths(self):
        return self.files.keys() | self.links.keys()

    def check_absent(self, relative):
        name = relative.as_posix()
        if (name in self.files or name in self.links or name in self.directories
                or any(p.as_posix() in self.links for p in relative.parents)):
            raise ComparisonError(f"intentionally absent path exists or has a linked parent: {name}")


def _verify_digest(digest, expected, name):
    if digest.hexdigest() != expected:
        raise ComparisonError(f"frozen oracle checksum differs: {name}")


def _read_text(tree, name, checksum=None):
    with tree.open(name) as source:
        data = source.read()
    if checksum is not None:
        _verify_digest(hashlib.sha256(data), checksum, name)
    try:
        if name.endswith(".gz"):
            return gzip.decompress(data).decode("utf-8")
        return data.decode("utf-8").replace("\r\n", "\n").replace("\r", "\n")
    except (gzip.BadGzipFile, EOFError, UnicodeDecodeError) as error:
        raise ComparisonError(f"invalid text file: {name}") from error


def _parse_delimited(path: Path, text: str):
    suffixes = path.suffixes
    effective = suffixes[-2] if len(suffixes) > 1 and suffixes[-1] == ".gz" else path.suffix
    delimiter = "\t" if effective in {".tsv", ".bed", ".gtf", ".txt"} else ","
    try:
        return list(csv.reader(text.splitlines(), delimiter=delimiter, strict=True))
    except csv.Error as error:
        raise ComparisonError(f"malformed delimited file: {path.name}") from error


def _parse_exact(path: Path, text: str):
    if path.suffix == ".json":
        try:
            return json.loads(text, parse_constant=lambda value: (_ for _ in ()).throw(ValueError(value)))
        except (json.JSONDecodeError, ValueError) as error:
            raise ComparisonError(f"malformed JSON: {path.name}") from error
    return _parse_delimited(path, text)


def _numeric_token(value: str):
    stripped = value.strip()
    if not stripped:
        return None
    try:
        result = float(stripped)
    except ValueError:
        return None
    if not math.isfinite(result):
        raise ComparisonError(f"non-finite numeric token: {value!r}")
    return result


def _compare_numeric(expected, expected_rows, actual_rows, absolute: float, relative: float):
    if len(expected_rows) != len(actual_rows):
        raise ComparisonError(f"row count differs: {expected.name}")
    for row_index, (expected_row, actual_row) in enumerate(zip(expected_rows, actual_rows)):
        if len(expected_row) != len(actual_row):
            raise ComparisonError(f"column count differs at row {row_index}: {expected.name}")
        for column_index, (left, right) in enumerate(zip(expected_row, actual_row)):
            left_number = _numeric_token(left)
            right_number = _numeric_token(right)
            if left_number is None or right_number is None:
                if left != right:
                    raise ComparisonError(
                        f"text differs at row {row_index}, column {column_index}: {expected.name}"
                    )
            elif not math.isclose(left_number, right_number, rel_tol=relative, abs_tol=absolute):
                raise ComparisonError(
                    f"number differs at row {row_index}, column {column_index}: {expected.name}"
                )


def _canonical_text(text: str, roots: tuple[Path, Path], approved: list[str]) -> str:
    allowed = {"elapsed_seconds", "workspace_root"}
    unknown = set(approved) - allowed
    if unknown:
        raise ComparisonError(f"unapproved canonicalization rules: {sorted(unknown)}")
    text = text.replace("\r\n", "\n")
    if "workspace_root" in approved:
        text = text.replace(str(REPOSITORY_ROOT), "<REPOSITORY_ROOT>")
        for root in roots:
            text = text.replace(str(root), "<WORKFLOW_ROOT>")
    if "elapsed_seconds" in approved:
        for pattern in ELAPSED_PATTERNS:
            text = pattern.sub("<ELAPSED>", text)
    return text


def _bam_index(tree, name):
    for suffix in (".csi", ".bai"):
        for candidate in (name + suffix, name[:-4] + suffix):
            target = tree.targets.get(candidate, candidate)
            if target in tree.files:
                return target
    raise ComparisonError(f"BAM validation failed for {name}: missing index")


def _bam_records(tree, name, metadata, checksum=None) -> list[str]:
    path = tree.root / name
    # HTSlib interprets this separator as a second, independent index path.
    if "##idx##" in str(path):
        raise ComparisonError("embedded BAM index paths are forbidden")
    # Validate legacy settings for old manifests and callers. Neither value
    # selects an executable: BAM comparisons use the active pysam library.
    if metadata.get("samtools") not in (None, "", "samtools", ".conda-env/bin/samtools"):
        raise ComparisonError("unapproved samtools in manifest")
    override = os.environ.get("FLORA_SAMTOOLS", "")
    if os.path.dirname(override) and not os.path.isabs(override):
        raise ComparisonError("FLORA_SAMTOOLS must be a tool name or an absolute path")

    import pysam

    required_tags = set(metadata.get("required_tags", []))
    require_index = metadata.get("require_index", True)
    with ExitStack() as stack:
        source = stack.enter_context(tree.open(name))
        if checksum is not None:
            # HTSlib needs a seekable descriptor. Stream the frozen BAM into a
            # private file during hashing, then decode those very same bytes.
            snapshot = stack.enter_context(tempfile.TemporaryFile())
            digest = hashlib.sha256()
            for block in iter(lambda: source.read(1024 * 1024), b""):
                digest.update(block)
                snapshot.write(block)
            _verify_digest(digest, checksum, name)
            snapshot.seek(0)
            source = snapshot
        index_name = None
        if require_index:
            index = stack.enter_context(tree.open(_bam_index(tree, name)))
            index_name = f"/dev/fd/{index.fileno()}"
        else:
            # Without an explicit index, a numeric .name can cause HTSlib
            # to probe the working directory for files such as "3.bai".
            source = f"/dev/fd/{source.fileno()}"
        try:
            bam = stack.enter_context(pysam.AlignmentFile(
                source, "rb", require_index=require_index, index_filename=index_name
            ))
            if not bam.is_bam:
                raise ComparisonError(f"expected BAM data: {path.name}")
            if require_index:
                bam.get_index_statistics()
            records = [line for line in bam.text.splitlines() if not line.startswith("@PG")]
            # Match view -h --no-PG, including unmapped records in file order.
            for record in bam.fetch(until_eof=True):
                missing = sorted(tag for tag in required_tags if not record.has_tag(tag))
                if missing:
                    raise ComparisonError(f"BAM record is missing tags {missing}: {path.name}")
                records.append(record.to_string())
            return records
        except (OSError, ValueError) as error:
            raise ComparisonError(f"BAM validation failed for {path.name}: {error}") from error


def _compare_artifact(expected, actual, oracle, name, artifact, tolerance):
    checksum = artifact.get("sha256")
    if not isinstance(checksum, str):
        raise ComparisonError(f"missing frozen oracle checksum: {oracle}")
    classification = artifact["classification"]
    if oracle in expected.links or name in actual.links:
        if oracle not in expected.links or name not in actual.links:
            raise ComparisonError(f"symlink type differs: {name}")
        _verify_digest(hashlib.sha256(os.fsencode(expected.links[oracle])), checksum, oracle)
        if expected.targets[oracle] != actual.targets[name]:
            raise ComparisonError(f"symlink target differs: {name}")
        return
    if classification == "byte_exact":
        digest = hashlib.sha256()
        with expected.open(oracle) as left, actual.open(name) as right:
            for block in iter(lambda: left.read(1024 * 1024), b""):
                digest.update(block)
                if right.read(len(block)) != block:
                    raise ComparisonError(f"bytes differ: {name}")
            if right.read(1):
                raise ComparisonError(f"bytes differ: {name}")
        _verify_digest(digest, checksum, oracle)
        return
    if classification == "parsed_exact" and oracle.endswith(".bam"):
        left = _bam_records(expected, oracle, artifact, checksum)
        right = _bam_records(actual, name, artifact)
        if left != right:
            raise ComparisonError(f"parsed content differs: {name}")
        return

    left = _read_text(expected, oracle, checksum)
    right = _read_text(actual, name)
    if classification == "parsed_exact":
        if _parse_exact(Path(oracle), left) != _parse_exact(Path(name), right):
            raise ComparisonError(f"parsed content differs: {name}")
    elif classification == "numeric_tolerance":
        _compare_numeric(
            Path(oracle),
            _parse_delimited(Path(oracle), left),
            _parse_delimited(Path(name), right),
            float(tolerance["absolute"]),
            float(tolerance["relative"]),
        )
    elif classification == "canonicalized_html_log":
        approved = artifact.get("canonicalize", [])
        roots = (expected.root, actual.root)
        if _canonical_text(left, roots, approved) != _canonical_text(right, roots, approved):
            raise ComparisonError(f"canonical content differs: {name}")
    else:
        raise ComparisonError(f"unsupported classification: {classification}")


def compare_tree(expected_root: Path, actual_root: Path, manifest: dict, scenario: str | None = None):
    with _tree(expected_root) as expected, _tree(actual_root) as actual:
        _compare_trees(expected, actual, manifest, scenario)


def _compare_trees(expected, actual, manifest, scenario):
    artifacts = [
        artifact
        for artifact in manifest.get("artifacts", [])
        if scenario is None or artifact.get("scenario") == scenario
    ]
    if not artifacts:
        raise ComparisonError("manifest has no artifacts for comparison")
    expected_paths = expected.paths()
    actual_paths = actual.paths()
    declared = set()
    oracle_declared = set()
    expected_present = set()
    actual_present = set()
    for artifact in artifacts:
        if set(artifact) - {
            "canonicalize", "classification", "oracle_path", "path", "required_tags", "require_index", "samtools", "scenario", "sha256"
        }:
            raise ComparisonError(f"unknown artifact keys for {artifact.get('path')!r}")
        relative = _relative_path(artifact.get("path"))
        path_text = relative.as_posix()
        if path_text in declared:
            raise ComparisonError(f"duplicate artifact path: {path_text}")
        declared.add(path_text)
        oracle_relative = _relative_path(artifact.get("oracle_path", artifact.get("path")))
        oracle_text = oracle_relative.as_posix()
        if oracle_text in oracle_declared:
            raise ComparisonError(f"duplicate oracle artifact path: {oracle_text}")
        oracle_declared.add(oracle_text)
        classification = artifact.get("classification")
        if classification not in CLASSIFICATIONS:
            raise ComparisonError(f"invalid classification for {path_text}")
        if classification == "intentionally_absent":
            expected.check_absent(oracle_relative)
            actual.check_absent(relative)
            continue
        expected_present.add(oracle_text)
        actual_present.add(path_text)
        if oracle_text not in expected_paths:
            raise ComparisonError(f"missing oracle path: {path_text}")
        if path_text not in actual_paths:
            raise ComparisonError(f"missing actual path: {path_text}")
        _compare_artifact(expected, actual, oracle_text, path_text, artifact, manifest["numeric_tolerance"])
    if expected_paths != expected_present:
        missing = sorted(expected_present - expected_paths)
        extra = sorted(expected_paths - expected_present)
        raise ComparisonError(f"oracle paths differ: missing={missing}, extra={extra}")
    if actual_paths != actual_present:
        missing = sorted(actual_present - actual_paths)
        extra = sorted(actual_paths - actual_present)
        raise ComparisonError(f"actual paths differ: missing={missing}, extra={extra}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--expected", required=True, type=Path)
    parser.add_argument("--actual", required=True, type=Path)
    parser.add_argument("--scenario")
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    try:
        compare_tree(args.expected, args.actual, manifest, args.scenario)
    except ComparisonError as error:
        parser.exit(1, f"workflow comparison failed: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
