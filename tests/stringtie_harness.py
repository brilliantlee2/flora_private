"""Build and run only the two repository C++ tests and pinned StringTie variants."""

from functools import cache
import importlib.util
import os
from pathlib import Path
import subprocess


PACKAGE = Path(__file__).resolve().parents[1] / "packaging/stringtie_input"
TESTS = PACKAGE / "tests"
VARIANTS = ("stock", "accelerated")
RELEASES = ("stringtie-2.2.2-stock", "stringtie-2.2.2-same-start")


@cache
def load_builder():
    spec = importlib.util.spec_from_file_location("stringtie_input_builder", PACKAGE / "build.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def compile_test(root, variant, *, build=None, flags=None):
    """Construct compiler arguments here. Callers cannot supply a command or source file."""
    tools = load_builder().toolchain
    env = tools.tool_environment()
    cxx = tools.compiler_argv(os.environ.get("CXX", "c++"), env["PATH"])
    root = root.resolve(strict=True)
    if variant == "index":
        exe = root / "index-test"
        steps = [["-O2", "-Wall", "-Wextra", "-Werror", "-I", PACKAGE, TESTS / "same_start.cpp", "-o", exe]]
    elif variant in VARIANTS:
        source = build / variant / "stringtie-2.2.2"
        dependency = build / "dependency" / load_builder().LIBDEFLATE["root"] / "libdeflate.a"
        exe = root / (variant + "-process-read")
        main = root / (variant + "-main.o")
        includes = ["-I" + str(d) for d in (source, source / "gclib", source / "htslib")]
        objects = list((source / "gclib").glob("*.o")) + [source / (n + ".o") for n in ("rlink", "tablemaker", "tmerge")]
        cppflags = tools.flag_argv(flags.get("cppflags", ""))
        ldflags = tools.flag_argv(flags.get("ldflags", ""))
        cxx += ["-O3", "-pthread", "-fsigned-char", *includes, *cppflags]
        steps = [
            ["-Dmain=stringtie_original_main", "-c", source / "stringtie.cpp", "-o", main],
            [TESTS / "process_read.cpp", main, *objects, source / "htslib/libhts.a", dependency,
             "-lz", "-lbz2", "-llzma", "-lm", *ldflags, "-o", exe],
        ]
    else:
        raise ValueError("Unknown StringTie test variant")
    for step in steps:
        output = step[-1]
        if output.exists() or output.is_symlink():
            raise ValueError(f"Expected a new test output: {output}")
        subprocess.run([*cxx, "-std=c++11", *step], check=True, shell=False, env=env,
                       cwd=root, stdin=subprocess.DEVNULL, timeout=180)
    return tools.checked_executable(exe)


def run_lookup(binary, lookup, *args):
    if lookup not in ("linear", "indexed"):
        raise ValueError("invalid StringTie lookup mode")
    if binary.name not in (*RELEASES, "index-test", "stock-process-read", "accelerated-process-read"):
        raise ValueError("Unknown StringTie test executable")
    tools = load_builder().toolchain
    binary = tools.checked_executable(binary)
    env = tools.tool_environment()
    env["STRINGTIE_INPUT_LOOKUP"] = lookup
    return subprocess.run([str(binary), *args], env=env, stdin=subprocess.DEVNULL,
                          shell=False, check=True, capture_output=True, timeout=120)
