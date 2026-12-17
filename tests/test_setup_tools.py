import hashlib
import importlib.util
import io
import json
import os
import sys
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch
from urllib.error import URLError


ROOT = Path(__file__).resolve().parents[1]


def load_script(relative):
    spec = importlib.util.spec_from_file_location(Path(relative).stem, ROOT / "packaging" / relative)
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    return script


SETUP = load_script("setup_tools.py")
BUILD = load_script("stringtie_input/build.py")
COMPILE = load_script("compile_python_assets.py")


def executable(version):
    return f"#!/bin/sh\nprintf '%s\\n' '{version}'\n".encode()


class SetupToolsTests(unittest.TestCase):
    def test_directory_precedence(self):
        with patch.dict(os.environ, {"FLORA_TOOLS_DIR": "/chosen", "XDG_DATA_HOME": "/xdg"}, clear=True):
            self.assertEqual(SETUP.resolve_tools_dir(Path("/explicit")), Path("/explicit"))
            self.assertEqual(SETUP.resolve_tools_dir(None), Path("/chosen"))
            del os.environ["FLORA_TOOLS_DIR"]
            self.assertEqual(SETUP.resolve_tools_dir(None), Path("/xdg/flora/tools"))
            del os.environ["XDG_DATA_HOME"]
            with patch.object(Path, "home", return_value=Path("/user")):
                self.assertEqual(SETUP.resolve_tools_dir(None), Path("/user/.local/share/flora/tools"))

    def fixtures(self, root):
        asset_root = root / "assets"
        asset_root.mkdir()
        archives = root / "archives"
        archives.mkdir()
        config = json.loads((ROOT / "runtime-tools.json").read_text())
        bonefish = config["bonefish"]["releases"]["linux-x86_64"]
        archive = archives / bonefish["archive"]
        with tarfile.open(archive, "w:gz") as tar:
            data = executable("bonefish 0.5.0")
            item = tarfile.TarInfo(bonefish["member"])
            item.size = len(data)
            tar.addfile(item, io.BytesIO(data))
        bonefish["sha256"] = hashlib.sha256(archive.read_bytes()).hexdigest()
        for name in ("source", "libdeflate"):
            spec = config["stringtie"][name]
            data = name.encode()
            (archives / spec["archive"]).write_bytes(data)
            spec["sha256"] = hashlib.sha256(data).hexdigest()
        (asset_root / "runtime-tools.json").write_text(json.dumps(config))
        return asset_root, archives

    def test_offline_install_repeat_and_integrity_failure(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            assets, archives = self.fixtures(root)
            tools = root / "tools"
            tools.mkdir()
            (tools / "bin").mkdir()
            note = tools / "bin/independent"
            note.write_text("keep")

            def build(_assets, _source, _libdeflate, _build_dir, _jobs, output):
                output.write_bytes(executable("2.2.2") + b"# STRINGTIE_INPUT_LOOKUP\n")
                output.chmod(0o755)
                return {"patch": "same-start-candidate-index-v1",
                        "index_sha256": "5035220a2872d4155c9569345f713bdc65d176772c48592705c29b2a1dc187bb"}

            with patch.object(SETUP, "build_stringtie", side_effect=build) as builder:
                self.assertTrue(SETUP.install(tools, archives, 1, assets, "linux-x86_64"))
                self.assertFalse(SETUP.install(tools, None, 1, assets, "linux-x86_64"))
                self.assertEqual(builder.call_count, 1)
                self.assertTrue((tools / "bin/bonefish").is_file())
                self.assertTrue((tools / "bin/stringtie-2.2.2-same-start").is_file())
                self.assertEqual(note.read_text(), "keep")
                (tools / "bin/bonefish").write_text("modified")
                with self.assertRaisesRegex(ValueError, "integrity"):
                    SETUP.install(tools, archives, 1, assets, "linux-x86_64")
                self.assertEqual((tools / "bin/bonefish").read_text(), "modified")

    def test_unmanaged_executable_is_preserved(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            assets, archives = self.fixtures(root)
            tools = root / "tools"
            (tools / "bin").mkdir(parents=True)
            existing = tools / "bin/bonefish"
            existing.write_text("external")
            with self.assertRaisesRegex(ValueError, "already exists"):
                SETUP.install(tools, archives, 1, assets, "linux-x86_64")
            self.assertEqual(existing.read_text(), "external")
            self.assertFalse((tools / "installed-tools.json").exists())

    def test_online_download_retries_a_transport_failure(self):
        data = b"pinned archive"
        spec = {
            "archive": "test.tar.gz",
            "url": BUILD.STRINGTIE["url"],
            "sha256": hashlib.sha256(data).hexdigest(),
        }
        with tempfile.TemporaryDirectory() as temp:
            with patch.object(SETUP, "build_opener") as opener, patch.object(SETUP.time, "sleep"):
                opener.return_value.open.side_effect = [URLError("temporary failure"), io.BytesIO(data)]
                path = SETUP.obtain_archive(spec, None, Path(temp))
                self.assertEqual(path.read_bytes(), data)
                self.assertEqual(opener.return_value.open.call_count, 2)

    def test_failed_connection_does_not_delete_a_preexisting_file(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "cache"
            path.write_bytes(b"keep")
            with patch.object(SETUP, "build_opener") as opener, patch.object(SETUP.time, "sleep"):
                opener.return_value.open.side_effect = URLError("offline")
                with self.assertRaisesRegex(ValueError, "Could not download"):
                    SETUP.download_archive(BUILD.STRINGTIE["url"], path)
            self.assertEqual(path.read_bytes(), b"keep")

    def test_refuses_untrusted_hosts_and_archive_paths_before_download(self):
        spec = BUILD.STRINGTIE
        with patch.object(SETUP, "build_opener") as opener:
            for name in ("../file", "/file", "sub/file", "..", ""):
                with self.subTest(name=name), self.assertRaises(ValueError):
                    SETUP.obtain_archive(dict(spec, archive=name), None, Path.cwd())
            for url in (spec["url"].replace("https:", "http:"),
                        spec["url"].replace("github.com", "github.com.invalid"),
                        spec["url"].replace("github.com", "github.com@localhost")):
                with self.subTest(url=url), self.assertRaises(ValueError):
                    SETUP.download_archive(url, Path("archive"))
                with self.subTest(url=url), self.assertRaises(ValueError):
                    SETUP.HTTPSRedirectHandler().redirect_request(None, None, 302, "", {}, url)
            opener.assert_not_called()

    def test_download_does_not_follow_a_dangling_destination_or_clobber_existing_files(self):
        with tempfile.TemporaryDirectory() as temp:
            cache = Path(temp) / "archive"
            external = Path(temp) / "outside"
            cache.symlink_to(external)
            with self.assertRaises(ValueError):
                BUILD.obtain(cache, BUILD.STRINGTIE, True)
            self.assertFalse(external.exists())
            cache.unlink()
            data = b"archive"

            def race(url, partial):
                partial.write_bytes(data)
                cache.write_bytes(b"external")

            spec = dict(BUILD.STRINGTIE, sha256=hashlib.sha256(data).hexdigest())
            with patch.object(BUILD.setup_tools, "download_archive", race):
                with self.assertRaises(FileExistsError):
                    BUILD.obtain(cache, spec, True)
            self.assertEqual(cache.read_bytes(), b"external")
            self.assertEqual(list(Path(temp).iterdir()), [cache])

    def test_version_probe_is_limited_to_regular_known_tools(self):
        with tempfile.TemporaryDirectory() as tmp, patch("subprocess.run") as run:
            root = Path(tmp).resolve()
            tool = root / SETUP.BONEFISH
            other = root / "other"
            other.touch(mode=0o700)
            with self.assertRaises(ValueError):
                SETUP.toolchain.executable_version(other)
            tool.symlink_to(other)
            with self.assertRaises(ValueError):
                SETUP.toolchain.executable_version(tool)
            tool.unlink()
            tool.touch()
            tool.chmod(0o702)
            with self.assertRaises(ValueError):
                SETUP.toolchain.executable_version(tool)
            run.assert_not_called()
            tool.chmod(0o700)
            run.return_value.returncode = 0
            run.return_value.stdout = "bonefish 0.5.0\n"
            run.return_value.stderr = ""
            with patch.dict(os.environ, MAKEFLAGS="unsafe", BASH_ENV="startup"):
                self.assertEqual(SETUP.toolchain.executable_version(tool), "bonefish 0.5.0")
            self.assertEqual(run.call_args.args[0], [str(tool), "--version"])
            self.assertFalse(run.call_args.kwargs["shell"])
            for key in ("BASH_ENV", "MAKEFLAGS"):
                self.assertNotIn(key, run.call_args.kwargs["env"])

    def test_builder_cannot_be_supplied_by_an_external_assets_directory(self):
        with tempfile.TemporaryDirectory() as tmp, patch("subprocess.run") as run:
            root = Path(tmp).resolve()
            folder = root / "packaging/stringtie_input"
            folder.mkdir(parents=True)
            (folder / "build.py").write_text("raise AssertionError('unexpected import')")
            (folder / "same_start_index.h").touch()
            with self.assertRaisesRegex(ValueError, "bundled"):
                SETUP.build_stringtie(root, root, root, root / "build", 2, root / "out")
            run.assert_not_called()

    def test_build_flags_reject_world_writable_search_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            public = root / "public"
            public.mkdir()
            public.chmod(0o777)
            alias = root / "alias"
            alias.symlink_to(public)
            for flags in (f"-I{public}", f"-L {public}", f"-isystem {alias}", f"-Wl,-rpath,{public}",
                          f"-Wl,-rpath={root}:{alias}", f"-Wl,-rpath -Wl,{public}"):
                with self.subTest(flags=flags), self.assertRaisesRegex(ValueError, "search directory"):
                    BUILD.toolchain.flag_argv(flags)
            self.assertEqual(BUILD.toolchain.flag_argv(f"-I{root}"), [f"-I{root}"])

    def test_unsafe_install_directory_is_rejected_before_build_and_on_publication(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(SETUP, "build_stringtie") as build:
            root = Path(tmp).resolve()
            assets, archives = self.fixtures(root)
            tools, stage = root / "tools", root / "stage"
            bin_dir = tools / "bin"
            bin_dir.mkdir(parents=True)
            stage.mkdir()
            (stage / SETUP.BONEFISH).write_text("new")
            (stage / SETUP.RECEIPT).write_text("new")
            for directory in (tools, bin_dir):
                directory.chmod(0o777)
                with self.subTest(directory=directory), self.assertRaisesRegex(ValueError, "directory"):
                    SETUP.install(tools, archives, 1, assets, "linux-x86_64")
                build.assert_not_called()
                with self.assertRaisesRegex(ValueError, "directory"):
                    SETUP.publish(stage, bin_dir, tools / SETUP.RECEIPT, (SETUP.BONEFISH,))
                self.assertFalse((bin_dir / SETUP.BONEFISH).exists())
                directory.chmod(0o755)

    def test_embedded_builder_reports_bad_directories_to_installer(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "whitespace"):
                BUILD.main(["--build-root", str(Path(tmp) / "bad root")], installed=True)

    @unittest.skipUnless(os.environ.get("STRINGTIE_INPUT_ARCHIVE"), "set STRINGTIE_INPUT_ARCHIVE")
    def test_prepare_only_records_builder_and_toolchain_without_child_process(self):
        with tempfile.TemporaryDirectory() as tmp, patch("subprocess.Popen") as launch:
            root = Path(tmp).resolve() / "prepared"
            BUILD.main(["--prepare-only", "--archive", os.environ["STRINGTIE_INPUT_ARCHIVE"],
                        "--build-root", str(root)])
            launch.assert_not_called()
            info = json.loads((root / "build-provenance.json").read_text())
            self.assertEqual(info["commands"], [])
            self.assertEqual(info["builder_sha256"], BUILD.sha256(Path(BUILD.__file__)))
            self.assertEqual(info["toolchain_sha256"], BUILD.sha256(Path(BUILD.toolchain.__file__)))

    def test_native_build_rejects_dependency_directory_alias_before_make(self):
        with tempfile.TemporaryDirectory() as tmp, patch("subprocess.run") as run:
            root = Path(tmp).resolve()
            build = root / "build"
            build.mkdir()
            alias = build / "dependency"
            alias.symlink_to(root, target_is_directory=True)
            with patch.object(BUILD.toolchain, "build_tool", side_effect=lambda name, search: "/bin/" + name):
                plan = BUILD.toolchain.StringTieBuild(build, 2, "cc", "c++")
            with self.assertRaisesRegex(ValueError, "directory"):
                list(plan.compile(alias, build, build))
            run.assert_not_called()

    def test_make_assignments_reject_shell_syntax_and_unexpected_tools(self):
        for compiler in ("", "sh", "python3", "cc; other", "cc $(other)", "cc\nother", "g++ -fplugin=foreign"):
            with self.subTest(compiler=compiler), self.assertRaises(ValueError):
                BUILD.toolchain.compiler_argv(compiler)
        for value in ("-g $(shell other)", "-Ipath && other", "-Wl,-plugin,foreign", "@args"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                BUILD.toolchain.build_flags({"CPPFLAGS": value})
        with patch.object(BUILD.toolchain, "build_tool", side_effect=lambda name, search: "/bin/" + name):
            self.assertEqual(BUILD.toolchain.compiler_argv("ccache x86_64-conda-linux-gnu-c++ -O3"),
                             ["/bin/ccache", "/bin/x86_64-conda-linux-gnu-c++", "-O3"])
        self.assertEqual(BUILD.toolchain.flag_argv("'-I/path with space' -Wl,-rpath,/lib"),
                         ["-I/path with space", "-Wl,-rpath,/lib"])

    def test_build_environment_filters_make_overrides_and_unsafe_search_paths(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            public = root / "public"
            public.mkdir()
            public.chmod(0o777)
            controlled = root / "toolchain"
            controlled.mkdir()
            path = os.pathsep.join(("", ".", "relative", str(public), str(controlled)))
            settings = {"PATH": path, "CXX": "clang++", "CFLAGS": "-O2", "SDKROOT": str(root),
                        "CONDA_PREFIX": str(root), "MAKEFILES": "local", "MAKEFLAGS": "-k",
                        "BASH_ENV": "startup", "LD_PRELOAD": "module", "PYTHONPATH": "local",
                        "CCACHE_PREFIX": "wrapper", "UNRELATED_SECRET": "private"}
            with patch.dict(os.environ, settings, clear=True):
                env = SETUP.toolchain.build_environment()
                self.assertEqual(env["PATH"], str(controlled))
                for key in ("CXX", "CFLAGS", "SDKROOT", "CONDA_PREFIX"):
                    self.assertEqual(env[key], settings[key])
                for key in ("MAKEFILES", "MAKEFLAGS", "BASH_ENV", "LD_PRELOAD", "PYTHONPATH",
                            "CCACHE_PREFIX", "UNRELATED_SECRET"):
                    self.assertNotIn(key, env)
                self.assertEqual(os.environ["PATH"], path)

    def test_compiler_and_wrapper_reject_relative_paths_with_directories(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / "ccache").touch(mode=0o755)
            for compiler in ("./cc", "bin/clang++", "../bin/g++", "./ccache cc", "ccache ./cc"):
                with self.subTest(compiler=compiler), self.assertRaisesRegex(ValueError, "absolute"):
                    BUILD.toolchain.compiler_argv(compiler, str(root))

    def test_bare_compiler_and_wrapper_use_filtered_search_directories(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            public = root / "public"
            public.mkdir()
            public.chmod(0o777)
            for directory in (public, root):
                (directory / "ccache").touch(mode=0o755)
                (directory / "clang").touch(mode=0o755)
                (directory / "clang++").symlink_to("clang")
            search = os.pathsep.join(("", ".", str(public), str(root)))
            self.assertEqual(BUILD.toolchain.compiler_argv("ccache clang++ -O2", search),
                             [str(root / "ccache"), str(root / "clang++"), "-O2"])
            (root / "clang").chmod(0o644)
            with self.assertRaises(ValueError):
                BUILD.toolchain.compiler_argv(str(root / "clang++"))

    def test_conda_prefix_and_derived_directories_must_be_safe(self):
        with tempfile.TemporaryDirectory() as temp, patch.object(SETUP.platform, "system", return_value="Linux"):
            root = Path(temp)
            prefix = root / "conda"
            (prefix / "include").mkdir(parents=True)
            (prefix / "lib").mkdir()
            alias = root / "alias"
            alias.symlink_to(prefix)
            with patch.dict(os.environ, {"CONDA_PREFIX": str(alias)}, clear=True):
                (prefix / "lib").chmod(0o777)
                env = SETUP.toolchain.build_environment()
                self.assertEqual(env["CPPFLAGS"], f"-I{alias / 'include'}")
                self.assertNotIn("LDFLAGS", env)
                prefix.chmod(0o777)
                env = SETUP.toolchain.build_environment()
                self.assertNotIn("CONDA_PREFIX", env)
                self.assertNotIn("CPPFLAGS", env)
                os.environ["CONDA_PREFIX"] = "."
                self.assertNotIn("CONDA_PREFIX", SETUP.toolchain.tool_environment())

    def test_homebrew_preserves_xz_alias_but_skips_writable_directories(self):
        with tempfile.TemporaryDirectory() as temp, patch.object(SETUP.platform, "system", return_value="Darwin"):
            root = Path(temp)
            xz = root / "Cellar" / "xz"
            (xz / "lib").mkdir(parents=True)
            (xz / "include").mkdir()
            (root / "opt").mkdir()
            alias = root / "opt" / "xz"
            alias.symlink_to(xz)
            with patch.dict(os.environ, {"HOMEBREW_PREFIX": str(root)}, clear=True):
                (xz / "include").chmod(0o777)
                env = SETUP.toolchain.build_environment()
                self.assertNotIn("CPPFLAGS", env)
                self.assertIn(f"-L{alias / 'lib'}", env["LDFLAGS"])
                for directory in (xz, root / "opt", root):
                    with self.subTest(directory=directory):
                        directory.chmod(0o777)
                        self.assertNotIn(str(alias), SETUP.toolchain.build_environment().get("LDFLAGS", ""))
                        directory.chmod(0o755)

    def test_compiler_path_preserves_alias_but_rejects_world_writable_tools(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            program = root / "clang"
            program.write_bytes(executable("test"))
            program.chmod(0o755)
            alias = root / "clang++"
            alias.symlink_to(program)
            self.assertEqual(BUILD.toolchain.compiler_argv(str(alias)), [str(alias)])
            program.chmod(0o777)
            with self.assertRaises(ValueError):
                BUILD.toolchain.compiler_argv(str(alias))

    def test_archive_accepts_pinned_input_alias_and_rejects_moved_target(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            cache, source = root / "cache", root / "source"
            source.write_bytes(b"archive")
            cache.symlink_to(source)
            spec = dict(BUILD.STRINGTIE, sha256=hashlib.sha256(b"archive").hexdigest())
            self.assertEqual(BUILD.obtain(cache, spec, False), cache)
            real_open = os.open

            def replace_before_open(path, flags, *args, **kwargs):
                source.unlink()
                other = root / "other"
                other.write_bytes(b"archive")
                source.symlink_to(other)
                return real_open(path, flags, *args, **kwargs)

            with patch.object(os, "open", side_effect=replace_before_open), self.assertRaises(OSError):
                BUILD.obtain(cache, spec, False)

    def test_publish_rejects_bin_link_created_during_installation(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            stage, external = root / "stage", root / "external"
            stage.mkdir()
            external.mkdir()
            (stage / SETUP.BONEFISH).write_text("new")
            (stage / SETUP.RECEIPT).write_text("new")
            (root / "bin").symlink_to(external)
            with self.assertRaises((OSError, ValueError)):
                SETUP.publish(stage, root / "bin", root / SETUP.RECEIPT, (SETUP.BONEFISH,))
            self.assertEqual(list(external.iterdir()), [])
            self.assertFalse((root / SETUP.RECEIPT).exists())

    @unittest.skipUnless(sys.version_info[:2] == (3, 11), "release bytecode uses CPython 3.11")
    def test_bytecode_matches_checked_hash_compile_with_public_filename(self):
        import py_compile
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "example.py"
            source.write_text("def nested():\n    return [i for i in range(5)]\n")
            with patch.object(sys, "argv", ["compile", "--output-dir", str(root / "out"), str(source)]):
                self.assertEqual(COMPILE.main(), 0)
            reference = root / "reference.pyc"
            py_compile.compile(str(source), cfile=str(reference), dfile="flora/scripts/example.py",
                               doraise=True, invalidation_mode=py_compile.PycInvalidationMode.CHECKED_HASH)
            self.assertEqual((root / "out/example.pyc").read_bytes(), reference.read_bytes())

    def test_bad_archive_does_not_publish_outputs(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            assets, archives = self.fixtures(root)
            (archives / "libdeflate.tar.gz").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                SETUP.install(root / "tools", archives, 1, assets, "linux-x86_64")
            self.assertFalse((root / "tools/bin").exists())
            self.assertFalse((root / "tools/.setup-tools.lock").exists())

    def test_publish_removes_its_own_output_on_a_racing_external_collision(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            stage, bin_dir = root / "stage", root / "bin"
            stage.mkdir()
            names = (SETUP.BONEFISH, SETUP.STRINGTIE)
            for name in (*names, SETUP.RECEIPT):
                (stage / name).write_text("new")
            external = bin_dir / SETUP.STRINGTIE
            link = os.link

            def introduce_collision(source, target, **kwargs):
                if target == external.name:
                    external.write_text("external")
                link(source, target, **kwargs)

            receipt = root / SETUP.RECEIPT
            with patch.object(SETUP.os, "link", side_effect=introduce_collision):
                with self.assertRaises(FileExistsError):
                    SETUP.publish(stage, bin_dir, receipt, names)
            self.assertFalse((bin_dir / SETUP.BONEFISH).exists())
            self.assertEqual(external.read_text(), "external")
            self.assertFalse(receipt.exists())

    def test_archive_symlink_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            archive = root / "unsafe.tar.gz"
            member = "bonefish/bonefish"
            with tarfile.open(archive, "w:gz") as tar:
                item = tarfile.TarInfo(member)
                item.type = tarfile.SYMTYPE
                item.linkname = "/some/other/executable"
                tar.addfile(item)
            with self.assertRaisesRegex(ValueError, "regular"):
                SETUP.extract_bonefish(archive, member, root / "output")
            self.assertFalse((root / "output").exists())


if __name__ == "__main__":
    unittest.main()
