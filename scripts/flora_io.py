"""Local file policy shared by Flora's source and embedded Python stages.

Explicit CLI paths can point outside the working directory (including ../
and symlinked input data). Names derived from a sample or label must instead
be single path components. Only use trusted, user-controlled output directories.
"""

import os
import re
import stat
from pathlib import Path


# The XLSX reader and writer use the same SpreadsheetML vocabulary.
SPREADSHEET_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"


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


def open_input(value, mode="rb", **kwargs):
    """Open local data, allowing input links but checking the opened file."""
    if mode not in ("r", "rt", "rb"):
        raise ValueError("Expected a read-only mode")
    path = local_path(value)
    expected = path.stat()
    if not stat.S_ISREG(expected.st_mode):
        raise FileNotFoundError(f"Expected a regular input file: {path}")

    def opener(name, flags):
        fd = os.open(path.resolve(strict=True), flags | os.O_NONBLOCK | os.O_NOFOLLOW)
        try:
            actual = os.fstat(fd)
            if not stat.S_ISREG(actual.st_mode) or not os.path.samestat(expected, actual):
                raise ValueError(f"Input changed while opening: {name}")
            return fd
        except BaseException:
            os.close(fd)
            raise

    return open(path, mode, opener=opener, **kwargs)


def _output_fd(directory, name, flags):
    # Never follow a swapped link or truncate an unverified inode.
    flags = (flags & ~os.O_TRUNC) | os.O_NOFOLLOW | os.O_NONBLOCK
    try:
        expected = os.stat(name, dir_fd=directory, follow_symlinks=False)
    except FileNotFoundError:
        expected = None
        flags |= os.O_EXCL
    else:
        if not stat.S_ISREG(expected.st_mode) or expected.st_nlink != 1:
            raise ValueError(f"Expected a regular output with one link: {name}")
        flags &= ~os.O_CREAT
    fd = os.open(name, flags, 0o666, dir_fd=directory)
    try:
        actual = os.fstat(fd)
        if (not stat.S_ISREG(actual.st_mode) or actual.st_nlink != 1
                or (expected is not None and not os.path.samestat(expected, actual))):
            raise ValueError(f"Output changed while opening: {name}")
        os.ftruncate(fd, 0)
        return fd
    except BaseException:
        os.close(fd)
        raise


def open_output(value, mode="w", **kwargs):
    """Pin the selected directory and validate the actual file before truncating."""
    if mode not in ("w", "wt", "wb", "w+b"):
        raise ValueError("Expected an output mode")
    path = local_path(value)
    parent = path.parent.stat()
    flags = getattr(os, "O_PATH", os.O_RDONLY) | os.O_DIRECTORY | os.O_NOFOLLOW
    directory = os.open(path.parent.resolve(strict=True), flags)
    try:
        if not os.path.samestat(parent, os.fstat(directory)):
            raise ValueError(f"Output directory changed: {path.parent}")
        return open(path, mode, opener=lambda _, flags: _output_fd(directory, path.name, flags), **kwargs)
    finally:
        os.close(directory)


def open_chunk_output(path):
    # ZIP append needs to read the central directory from the same descriptor.
    path = local_path(path)
    return open_output(path, "w+b" if path.suffix.lower() == ".zip" else "wb")


def _compression(stream):
    # pandas cannot infer compression from a binary handle. Use the name
    # supplied by the caller, including the suffix of a symlinked input.
    from pandas.io.common import infer_compression
    return infer_compression(stream.name, "infer")


def read_csv(path, **kwargs):
    import pandas as pd

    with open_input(path) as stream:
        return pd.read_csv(stream, compression=_compression(stream), **kwargs)


def iter_csv(path, *, chunksize, **kwargs):
    import pandas as pd

    with open_input(path) as stream:
        with pd.read_csv(stream, compression=_compression(stream), chunksize=chunksize, **kwargs) as reader:
            yield from reader


def write_csv_chunk(frame, stream, **kwargs):
    compression = _compression(stream)
    if compression == "tar":
        # Preserve the archive member name and optional outer compression.
        compression = {"method": "tar", "name": stream.name}
    frame.to_csv(stream, compression=compression, **kwargs)


def write_csv(frame, path, **kwargs):
    path = local_path(path)
    if path.suffix.lower() == ".zst":
        # Check the optional codec before truncating an existing output.
        from importlib import import_module
        import_module("zstandard")
    with open_output(path, "wb") as stream:
        write_csv_chunk(frame, stream, **kwargs)


def tool_path(name):
    """Search only absolute, non-world-writable tool directories."""
    if name not in ("bedtools", "samtools"):
        raise ValueError("Unexpected analysis tool")
    for directory in os.get_exec_path():
        if not os.path.isabs(directory):
            continue
        candidate = Path(directory) / name
        try:
            target = candidate.resolve(strict=True)
            mode = target.stat().st_mode
            permissions = mode | candidate.parent.stat().st_mode | target.parent.stat().st_mode
            if stat.S_ISREG(mode) and os.access(candidate, os.X_OK) and not (permissions & stat.S_IWOTH):
                return str(candidate)
        except (OSError, RuntimeError):
            continue
    return None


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
