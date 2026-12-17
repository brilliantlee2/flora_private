"""Build the pinned native tools and check versions in a restricted environment."""

import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import stat
import subprocess


def is_tool_directory(value):
    # Follow installed directory aliases but keep the selected name in flags.
    path = Path(value)
    if not path.is_absolute():
        return False
    try:
        mode = path.stat().st_mode
    except OSError:
        return False
    return stat.S_ISDIR(mode) and not (mode & stat.S_IWOTH)


def tool_search_path(value):
    return os.pathsep.join(entry for entry in value.split(os.pathsep) if is_tool_directory(entry))


def tool_environment():
    # Only pass settings needed by the selected toolchain. In particular,
    # exclude Make overrides, shell startup files, loader hooks and secrets.
    keys = ("HOME", "USER", "TMPDIR", "TMP", "TEMP", "LANG", "LC_ALL", "LC_CTYPE",
            "CONDA_PREFIX", "CONDA_BUILD_SYSROOT", "HOMEBREW_PREFIX", "SDKROOT",
            "MACOSX_DEPLOYMENT_TARGET", "DEVELOPER_DIR", "CCACHE_DIR", "SCCACHE_DIR",
            "CC", "CXX", "CPPFLAGS", "CFLAGS", "CXXFLAGS", "LDFLAGS")
    env = {key: os.environ[key] for key in keys if key in os.environ}
    for key in ("CONDA_PREFIX", "HOMEBREW_PREFIX"):
        if key in env and not is_tool_directory(env[key]):
            del env[key]
    for key in ("PATH", "CPATH", "C_INCLUDE_PATH", "CPLUS_INCLUDE_PATH", "LIBRARY_PATH", "LD_LIBRARY_PATH"):
        directories = tool_search_path(os.environ.get(key, ""))
        if directories:
            env[key] = directories
    env.setdefault("PATH", os.defpath)
    return env


def build_environment():
    env = tool_environment()
    prefixes = []
    if conda_prefix := env.get("CONDA_PREFIX"):
        prefixes.append(Path(conda_prefix))
    if platform.system() == "Darwin":
        brew = Path(os.environ.get("HOMEBREW_PREFIX") or "/opt/homebrew")
        if is_tool_directory(brew) and is_tool_directory(brew / "opt"):
            prefixes.append(brew / "opt" / "xz")
    includes, libraries = [], []
    for prefix in prefixes:
        if not is_tool_directory(prefix):
            continue
        if is_tool_directory(prefix / "include"):
            includes.append(shlex.quote(f"-I{prefix / 'include'}"))
        if is_tool_directory(prefix / "lib"):
            libraries.extend(shlex.quote(flag) for flag in (f"-L{prefix / 'lib'}", f"-Wl,-rpath,{prefix / 'lib'}"))
    for name, args in (("CPPFLAGS", includes), ("LDFLAGS", libraries)):
        if args:
            env[name] = " ".join([env.get(name, ""), *args]).strip()
    return env


def _check_search_flags(args):
    # Check common compiler and linker search options, including a separate
    # -Wl argument for the path. Builds still require a trusted toolchain.
    tokens = (part for arg in args for part in (arg[4:].split(",") if arg.startswith("-Wl,") else [arg]))
    for token in tokens:
        if token.startswith("-Rpass"):
            continue  # Clang optimization diagnostics
        option = re.fullmatch(r"(-isystem|-iquote|-idirafter|-I|-L|-F|-R|--?rpath(?:-link)?)(.*)", token)
        if not option:
            continue
        paths = option[2].removeprefix("=") or next(tokens, "")
        for entry in paths.split(os.pathsep):
            path = Path(entry)
            if not entry or (not path.is_absolute() and option[1] in ("-R", "-rpath", "--rpath")):
                raise ValueError("unsafe compiler search directory")
            # Some toolchains add optional prefixes that do not exist yet.
            if path.is_absolute() and path.exists() and not is_tool_directory(path):
                raise ValueError(f"unsafe compiler search directory: {path}")


def flag_argv(value):
    # GNU Make expands assignments before passing recipes to the shell.
    # Allow ordinary compiler flags and quoted paths but no Make expansions,
    # command separators, response files or executable plugin arguments.
    if not re.fullmatch(r"""[\w /.,+:='\"%-]*""", value):
        raise ValueError("unsafe build flags")
    args = shlex.split(value)
    _check_search_flags(args)
    for arg in args:
        if arg.startswith(("-fplugin", "-specs", "--specs", "-wrapper", "-B",
                           "-Xclang", "-Xlinker", "--config", "--ld-path",
                           "-load", "-fpass-plugin", "-Wl,-plugin", "-Wl,--plugin")):
            raise ValueError("unexpected compiler or linker option")
    return args


def build_tool(name, search_path):
    # which() skips PATH for any name containing a directory component.
    if not os.path.isabs(name):
        if os.path.dirname(name):
            raise ValueError("Expected a bare build tool name or an absolute path")
        search_path = tool_search_path(search_path)
    found = shutil.which(name, mode=os.X_OK, path=search_path)
    if not found:
        raise ValueError(f"Missing build tool: {name}")
    # Preserve the invocation name (clang++ may be a link to clang).
    tool = Path(found)
    target = tool.resolve(strict=True)
    mode = target.stat().st_mode
    if (not stat.S_ISREG(mode) or mode & stat.S_IWOTH
            or not is_tool_directory(tool.parent)
            or not is_tool_directory(target.parent)):
        raise ValueError(f"Unsafe build tool: {tool}")
    if not re.fullmatch(r"[\w /.,+-]+", str(tool)):
        raise ValueError("unsafe tool path for Make")
    return str(tool)


def compiler_argv(value, search_path=None):
    args = flag_argv(value)
    index = 1 if args and Path(args[0]).name in {"ccache", "sccache"} else 0
    if len(args) <= index or not re.fullmatch(
            r"(?:[\w.]+-)*(?:cc|c\+\+|gcc|g\+\+|clang|clang\+\+|icc|icpc|icx|icpx)(?:-?[\d.]+)?",
            Path(args[index]).name):
        raise ValueError("expected a C/C++ compiler")
    if search_path is None:
        search_path = tool_environment()["PATH"]
    for i in range(index + 1):
        args[i] = build_tool(args[i], search_path)
    return args


def build_flags(environment):
    flags = {
        "cppflags": environment.get("CPPFLAGS", ""),
        "cflags": "-g -O3 " + environment.get("CFLAGS", ""),
        "cxxflags": "-g -O3 " + environment.get("CXXFLAGS", ""),
        "ldflags": environment.get("LDFLAGS", "-g"),
    }
    for value in flags.values():
        flag_argv(value)
    return flags


def checked_executable(path):
    """Only accept a regular installed or freshly built binary, never a symlink."""
    path = path.absolute()
    mode = path.lstat().st_mode
    if (not stat.S_ISREG(mode) or mode & stat.S_IWOTH
            or not is_tool_directory(path.parent) or not os.access(path, os.X_OK)):
        raise ValueError(f"Unsafe executable or directory: {path}")
    return path


def _version(argv, env):
    result = subprocess.run([*argv, "--version"], env=env, shell=False, stdin=subprocess.DEVNULL, timeout=30,
                            capture_output=True, text=True, check=False)
    output = (result.stdout + result.stderr).strip()
    if result.returncode or not output:
        raise ValueError(f"{argv[0]} version check failed (exit {result.returncode}): {output}")
    return output


def executable_version(path):
    if path.name not in {"bonefish", "stringtie-2.2.2-stock", "stringtie-2.2.2-same-start"}:
        raise ValueError("Expected a staged Flora tool")
    return _version([str(checked_executable(path))], tool_environment())


class StringTieBuild:
    """Only the verified source trees and the three required Make targets."""

    def __init__(self, root, jobs, cc, cxx, *, installed=False, prepare_only=False):
        if type(jobs) is not int or jobs < 1:
            raise ValueError("--jobs must be positive")
        if not root.is_absolute() or not re.fullmatch(r"[\w/.,+-]+", str(root)):
            raise ValueError("unsafe build root for Make")
        self.root = root
        self.env = build_environment() if installed else tool_environment()
        self.flags = build_flags(self.env)
        self.commands = []
        self.jobs = jobs
        if not prepare_only:
            search = self.env["PATH"]
            self.make = build_tool("make", search)
            self.cxx = compiler_argv(cxx, search)
            self.env.update(CC=shlex.join(compiler_argv(cc, search)), CXX=shlex.join(self.cxx))

    def compiler_version(self):
        return _version(self.cxx, self.env).splitlines()[0]

    def compile(self, dependency, stock, accelerated):
        f = self.flags
        cc, cxx = self.env["CC"], self.env["CXX"]

        def make(cwd, log_name, target, **variables):
            if (cwd.resolve(strict=True) != cwd or self.root not in cwd.parents
                    or target not in {"libdeflate.a", "lib-static", "release"}):
                raise ValueError("Unexpected Make directory or target")
            command = [self.make, f"-j{self.jobs}", target]
            command.extend(f"{key}={value}" for key, value in variables.items())
            self.commands.append(command)
            print("Building:", " ".join(command), flush=True)
            env = self.env
            if target == "release":
                # Upstream appends BASEFLAGS only when CXXFLAGS is inherited.
                env = dict(env, CXXFLAGS=f"{f['cxxflags']} {f['cppflags']}", LDFLAGS=f["ldflags"])
            with (self.root / f"{log_name}.log").open("ab") as stream:
                subprocess.run(command, cwd=cwd, env=env, shell=False, check=True,
                               stdin=subprocess.DEVNULL, stdout=stream, stderr=subprocess.STDOUT)

        make(dependency, "dependency", "libdeflate.a", CC=cc, CPPFLAGS=f["cppflags"], CFLAGS=f["cflags"])
        for name, source in (("stock", stock), ("same-start", accelerated)):
            # This target avoids the upstream build_lib.sh network download.
            make(source / "htslib", name, "lib-static", CC=cc, CPPFLAGS=f"-I{dependency} {f['cppflags']}",
                 CFLAGS=f"{f['cflags']} -Wall -fvisibility=hidden -DHAVE_LIBDEFLATE -DHAVE_LIBLZMA",
                 LDFLAGS=f["ldflags"])
            make(source, name, "release", CXX=cxx, LINKER=cxx, LIBBZ2="-lbz2", LIBLZMA="-llzma",
                 LIBDEFLATE=dependency / "libdeflate.a")
            yield name, source / "stringtie"
