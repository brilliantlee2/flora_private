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

    def test_make_assignments_reject_shell_syntax_and_unexpected_tools(self):
        for compiler in ("", "sh", "python3", "cc; other", "cc $(other)", "cc\nother", "g++ -fplugin=foreign"):
            with self.subTest(compiler=compiler), self.assertRaises(ValueError):
                BUILD.compiler_argv(compiler)
        for value in ("-g $(shell other)", "-Ipath && other", "-Wl,-plugin,foreign", "@args"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                BUILD.build_flags({"CPPFLAGS": value})
        with patch.object(BUILD, "build_tool", side_effect=lambda name, search: "/bin/" + name):
            self.assertEqual(BUILD.compiler_argv("ccache x86_64-conda-linux-gnu-c++ -O3"),
                             ["/bin/ccache", "/bin/x86_64-conda-linux-gnu-c++", "-O3"])
        self.assertEqual(BUILD.flag_argv("'-I/path with space' -Wl,-rpath,/lib"),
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
                env = SETUP.build_environment()
                self.assertEqual(env["PATH"], str(controlled))
                for key in ("CXX", "CFLAGS", "SDKROOT", "CONDA_PREFIX"):
                    self.assertEqual(env[key], settings[key])
                for key in ("MAKEFILES", "MAKEFLAGS", "BASH_ENV", "LD_PRELOAD", "PYTHONPATH",
                            "CCACHE_PREFIX", "UNRELATED_SECRET"):
                    self.assertNotIn(key, env)
                self.assertEqual(os.environ["PATH"], path)

    def test_compiler_path_preserves_alias_but_rejects_world_writable_tools(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            program = root / "clang"
            program.write_bytes(executable("test"))
            program.chmod(0o755)
            alias = root / "clang++"
            alias.symlink_to(program)
            self.assertEqual(BUILD.compiler_argv(str(alias)), [str(alias)])
            program.chmod(0o777)
            with self.assertRaises(ValueError):
                BUILD.compiler_argv(str(alias))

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
