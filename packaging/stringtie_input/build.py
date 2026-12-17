#!/usr/bin/env python3
"""Build optional, separately named stock/accelerated StringTie 2.2.2 binaries.

No installation, PATH manipulation, workflow changes or implicit downloads.
System zlib/bzip2/lzma development libraries are required. libdeflate is built
from the exact commit selected by the upstream StringTie build script.
"""

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[1]


def _load_setup_tools():
    # Load only the bundled sibling, including in the isolated bytecode release.
    module_path = HERE.parent / ("setup_tools" + Path(__file__).suffix)
    if module_path.is_symlink() or not module_path.is_file():
        raise ImportError("Expected the bundled setup_tools module")
    spec = importlib.util.spec_from_file_location("flora_setup_tools", module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


setup_tools = _load_setup_tools()
toolchain = setup_tools.toolchain
# Share download locations with setup-tools, but keep independent source
# digests here for the exact revisions the patch and make targets expect.
PINS = json.loads((REPOSITORY / "runtime-tools.json").read_text())["stringtie"]
STRINGTIE = {
    "url": PINS["source"]["url"],
    "sha256": "17382efe7240c0efb2ac5efd6493882d58797062b3cc713344fb1a0211cb8ce1",
    "root": "stringtie-2.2.2",
}
LIBDEFLATE = {
    "url": PINS["libdeflate"]["url"],
    "sha256": "8bc23999e454da31b8117db932b859107f1023d144ce89b4165cb819bfacdf2d",
    "root": "libdeflate-9b565afd996d8b798fc7b94cddcc7cfa49293050",
}
SOURCE_HASHES = {
    "rlink.cpp": "c0623a6f02f130ecfe914f60fcfbf05bf049ca734be220d9f8ede435307c0430",
    "rlink.h": "32478a9ca71ef7b5232a0ad772e75fc81575a4474c7ff8e7e3804c5b53c75d43",
}
OLD_LOOP = """\tif(!mergeMode) while(n>-1 && readlist[n]->start==brec.start) {
\t\tif(strand==readlist[n]->strand && (readlist[n]->longread==longr) && (!isunitig || (unitig_cov>0) == readlist[n]->unitig)) {
\t\t\tmatch=exonmatch(readlist[n]->segs,brec.exons);
\t\t\tif(match && (longreads || mixedMode)) match=deljuncmatch(readlist[n],brec.juncsdel); //DEL AWARE
\t\t}
\t\t//if(strand==readlist[n]->strand) match=exonmatch(readlist[n]->segs,brec.exons);
\t\tif(match) break; // this way I make sure that I keep the n of the matching readlist
\t\tn--;
\t}
"""
NEW_LOOP = """\tif(!mergeMode) {
\t\tif (!StringTieSameStartIndex::enabled()) {
""" + OLD_LOOP.replace("\tif(!mergeMode) while(", "\t\twhile(", 1) + """\t\t}
\t\telse {
\t\tconst std::vector<int>& candidates=bdata.same_start_candidates.find(
\t\t\treadlist, brec.exons, strand, longr, brec.start);
\t\tfor (auto candidate=candidates.rbegin(); candidate!=candidates.rend(); ++candidate) {
\t\t\tn=*candidate;
\t\t\tif(strand==readlist[n]->strand && (readlist[n]->longread==longr) && (!isunitig || (unitig_cov>0) == readlist[n]->unitig)) {
\t\t\t\tmatch=exonmatch(readlist[n]->segs,brec.exons);
\t\t\t\tif(match && (longreads || mixedMode)) match=deljuncmatch(readlist[n],brec.juncsdel); //DEL AWARE
\t\t\t}
\t\t\tif(match) break;
\t\t}
\t\t}
\t}
"""


def sha256(path):
    return setup_tools.sha256(Path(path))


def stream_sha256(stream):
    h = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
        h.update(chunk)
    return h.hexdigest()


def verify(path, expected):
    actual = sha256(path)
    if actual != expected:
        raise ValueError(f"SHA256 mismatch for {path}: expected {expected}, got {actual}")


def extract_verified(archive, destination, spec):
    if destination.exists() or destination.is_symlink():
        raise ValueError(f"refusing existing extraction directory: {destination}")
    # Hash and unpack the same private snapshot, even if the original
    # archive is replaced in a shared download directory during the build.
    with tempfile.TemporaryFile() as snapshot:
        with setup_tools.open_regular(archive) as source:
            shutil.copyfileobj(source, snapshot)
        snapshot.seek(0)
        if stream_sha256(snapshot) != spec["sha256"]:
            raise ValueError(f"SHA256 mismatch for {archive}")
        snapshot.seek(0)
        with tarfile.open(fileobj=snapshot, mode="r:gz") as tar:
            members = tar.getmembers()
            for member in members:
                path = Path(member.name)
                if (path.is_absolute() or ".." in path.parts or not path.parts
                        or path.parts[0] != spec["root"] or not (member.isfile() or member.isdir())):
                    raise ValueError(f"unsafe archive member: {member.name}")
            destination.mkdir(parents=True)
            tar.extractall(destination, members=members)
    return destination / spec["root"]


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError("upstream patch anchor is not unique; refusing patch")
    return text.replace(old, new, 1)


def apply_accelerator(source):
    for name, expected in SOURCE_HASHES.items():
        verify(source / name, expected)
    cpp = replace_once((source / "rlink.cpp").read_text(), OLD_LOOP, NEW_LOOP)
    header = (source / "rlink.h").read_text()
    header = replace_once(header, '#include "GArgs.h"', '#include "same_start_index.h"\n#include "GArgs.h"')
    header = replace_once(header, " GList<CReadAln> readlist;", " GList<CReadAln> readlist;\n StringTieSameStartIndex same_start_candidates;")
    header = replace_once(header, " void getReady(int currentstart, int currentend) {",
                          " void getReady(int currentstart, int currentend) {\n\t same_start_candidates.clear();")
    header = replace_once(header, "\treadlist.Clear();", "\tsame_start_candidates.clear();\n\treadlist.Clear();")
    (source / "rlink.cpp").write_text(cpp)
    (source / "rlink.h").write_text(header)
    header_path = source / "same_start_index.h"
    shutil.copyfile(HERE / "same_start_index.h", header_path)
    verify(header_path, PINS["index_sha256"])


def obtain(path, spec, fetch):
    try:
        verify(path, spec["sha256"])
    except FileNotFoundError:
        if path.is_symlink():
            raise ValueError(f"expected a regular archive: {path}") from None
    else:
        return path
    if not fetch:
        raise ValueError(f"missing {path}; supply archive or explicitly use --fetch")

    # --fetch is for the standalone builder. Use the same host and redirect
    # policy as setup-tools and never overwrite a racing destination.
    path.parent.mkdir(parents=True, exist_ok=True)
    path = path.parent.resolve(strict=True) / path.name
    with tempfile.TemporaryDirectory(dir=path.parent) as scratch:
        partial = Path(scratch) / path.name
        setup_tools.download_archive(spec["url"], partial)
        verify(partial, spec["sha256"])
        setup_tools.link_new_file(partial, path)
    return path


def main(argv=None, *, installed=False):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-root", type=Path, required=True, help="new directory outside the source repository")
    parser.add_argument("--archive", type=Path, help="verified StringTie source archive")
    parser.add_argument("--libdeflate-archive", type=Path)
    parser.add_argument("--fetch", action="store_true", help="allow downloads of the two hash-pinned archives")
    parser.add_argument("--prepare-only", action="store_true", help="extract and patch without compiling")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--cc", default=os.environ.get("CC", "cc"))
    parser.add_argument("--cxx", default=os.environ.get("CXX", "c++"))
    args = parser.parse_args(argv)

    def invalid(message):
        if installed:
            raise ValueError(message)
        parser.error(message)

    if args.jobs < 1:
        invalid("--jobs must be positive")
    if args.build_root.is_symlink():
        invalid("--build-root cannot be a symbolic link")
    root = args.build_root.resolve()
    if root.exists() or root == REPOSITORY or REPOSITORY in root.parents or root in REPOSITORY.parents:
        invalid("--build-root must be a new directory outside this repository")
    if not re.fullmatch(r"[\w/.,+-]+", str(root)):
        invalid("upstream makefiles require a --build-root without whitespace or shell syntax")
    native = toolchain.StringTieBuild(root, args.jobs, args.cc, args.cxx,
                                      installed=installed, prepare_only=args.prepare_only)
    # Make paths survive cwd changes; no upstream build scripts are invoked.
    root.mkdir(mode=0o700, parents=True)
    archive = obtain((args.archive or root / "stringtie.tar.gz").absolute(), STRINGTIE, args.fetch)
    stock = extract_verified(archive, root / "stock", STRINGTIE)
    accelerated = extract_verified(archive, root / "accelerated", STRINGTIE)
    apply_accelerator(accelerated)
    # platform.platform() can spawn system utilities via the caller's PATH.
    system = os.uname()
    metadata = {"stringtie": STRINGTIE, "libdeflate": LIBDEFLATE,
                "patch": "same-start-candidate-index-v1",
                "platform": "-".join((system.sysname, system.release, system.machine)),
                "lookup_control": {"variable": "STRINGTIE_INPUT_LOOKUP", "default": "indexed",
                                   "linear": "upstream reverse loop in the same binary",
                                   "unknown": "linear"},
                "index_sha256": sha256(HERE / "same_start_index.h"),
                "builder_sha256": sha256(Path(__file__)),
                "toolchain_sha256": sha256(Path(toolchain.__file__)),
                "upstream_file_sha256": SOURCE_HASHES,
                "patched_file_sha256": {name: sha256(accelerated / name) for name in SOURCE_HASHES},
                "system_compression_libraries": ["zlib", "bzip2", "lzma"],
                "flags": native.flags,
                "commands": native.commands, "binaries": {}}
    if not args.prepare_only:
        dependency_archive = obtain((args.libdeflate_archive or root / "libdeflate.tar.gz").absolute(), LIBDEFLATE, args.fetch)
        dependency = extract_verified(dependency_archive, root / "dependency", LIBDEFLATE)
        for name, binary in native.compile(dependency, stock, accelerated):
            output = root / f"stringtie-2.2.2-{name}"
            if not binary.is_file() or binary.is_symlink() or output.is_symlink() or output.exists():
                raise ValueError("expected a newly built regular StringTie executable")
            shutil.copy2(binary, output)
            version = toolchain.executable_version(output)
            if version != "2.2.2":
                raise ValueError(f"unexpected binary version: {version}")
            metadata["binaries"][name] = {"path": str(output), "sha256": sha256(output), "version": version,
                                          "patched": name != "stock"}
        metadata["compiler"] = native.compiler_version()
    (root / "build-provenance.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata["binaries"], indent=2))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (ValueError, OSError, subprocess.SubprocessError) as error:
        raise SystemExit(f"StringTie optional build failed: {error}; inspect build-root logs")
