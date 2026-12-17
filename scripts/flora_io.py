"""Local file policy shared by Flora's source and embedded Python stages.

Explicit CLI paths can point outside the working directory (including ../
and symlinked input data). Names derived from a sample or label must instead
be single path components. Only use trusted, user-controlled output directories.
"""

import os
import re
from pathlib import Path


def local_path(value):
    """Return an absolute local path before handing it to pandas or HTSlib."""
    raw = os.fspath(value)
    if (
        not raw
        or any(ord(c) < 32 for c in raw)
        or raw.startswith(("//", "\\\\"))
        or re.match(r"^[A-Za-z][A-Za-z0-9+.\-]*:", raw.lstrip())
        or "://" in raw
        or "##idx##" in raw
    ):
        raise ValueError("Expected a local filesystem path")
    # Keep symlink and suffix semantics for adjacent indexes and compression.
    return Path(raw).absolute()


def input_path(value):
    path = local_path(value)
    if not path.is_file():
        raise FileNotFoundError(f"Expected a regular input file: {path}")
    return path


def output_path(value):
    path = local_path(value)
    if path.is_symlink() or (path.exists() and not path.is_file()):
        raise ValueError(f"Expected a regular output file: {path}")
    return path


def filename(value):
    """Validate a name used to construct files under a selected directory."""
    if (
        not value
        or value in {".", ".."}
        or "/" in value
        or "\\" in value
        or any(ord(c) < 32 for c in value)
    ):
        raise ValueError("Expected a single filename component")
    return value


def output_subdirectory(root, name):
    path = local_path(root) / filename(name)
    if path.is_symlink():
        raise ValueError(f"Refusing to write through a directory link: {path}")
    path.mkdir(parents=True, exist_ok=True)
    return path
