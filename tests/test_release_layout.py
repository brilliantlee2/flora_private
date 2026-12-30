import unittest
from pathlib import Path
import re


PROJECT_ROOT = Path(__file__).resolve().parents[1]


class ReleaseLayoutTests(unittest.TestCase):
    def test_release_manifests_exist(self):
        for relative_path in [
            ".gitignore",
            "Cargo.toml",
            "Cargo.lock",
            "environment.yml",
            "environment.runtime.yml",
            "requirements.txt",
            "README.md",
            "README_zh-CN.md",
            "THIRD_PARTY_NOTICES.md",
            "licenses/Glycine-MIT.txt",
            "run_all.sh",
            "run_all_mixed_species.sh",
            "scripts/report_template.html",
            "scripts/report_zh.json",
            "scripts/report_language.js",
            "scripts/plotly-2.26.0.min.js",
            "packaging/build_binary_release.sh",
            "packaging/compile_python_assets.py",
            "packaging/refresh_binary_release_metadata.sh",
            "packaging/prepare_public_repository.sh",
            "docs/repository-templates/public/README.md",
            "docs/repository-templates/public/README_zh-CN.md",
            "docs/repository-templates/private/README.md",
            "docs/repository-templates/private/README_zh-CN.md",
            "src/glycine/mod.rs",
            "runtime_manifest.json",
            "runtime-tools.json",
            "packaging/setup_tools.py",
            "vendor/edlib_rs-0.1.2/Cargo.toml",
            "vendor/rust-htslib/Cargo.toml",
        ]:
            self.assertTrue((PROJECT_ROOT / relative_path).is_file(), relative_path)

    def test_binary_release_builds_and_stages_only_flora(self):
        script = (PROJECT_ROOT / "packaging/build_binary_release.sh").read_text(
            encoding="utf-8"
        )

        self.assertIn("--target x86_64-unknown-linux-gnu --bin flora", script)
        self.assertIn('"${STAGE_DIR}/flora"', script)
        self.assertIn('"${STAGE_DIR}/flora" --help', script)
        self.assertIn('"${STAGE_DIR}/flora" mixed --help', script)
        self.assertIn("flora [OPTIONS]", script)
        self.assertIn("flora mixed [OPTIONS]", script)
        self.assertNotIn("RUST_BINS=", script)
        self.assertNotIn('install -m 0755 "${ROOT_DIR}/run_all.sh"', script)
        self.assertNotIn('install -m 0755 "${ROOT_DIR}/run_all_mixed_species.sh"', script)
        self.assertNotIn('"${STAGE_DIR}/target/release"', script)

    def test_singularity_installs_and_checks_managed_alignment_tools(self):
        recipe = (PROJECT_ROOT / "packaging/singularity/Flora.def").read_text(encoding="utf-8")
        post = recipe.split("\n%post\n", 1)[1].split("\n%environment\n", 1)[0]
        environment = recipe.split("\n%environment\n", 1)[1].split("\n%runscript\n", 1)[0]
        checks = recipe.split("\n%test\n", 1)[1]

        install = "/opt/flora/flora setup-tools --tools-dir /opt/flora/tools"
        self.assertIn(install, post)
        self.assertLess(post.index("conda env create"), post.index(install))
        self.assertLess(post.index(install), post.index("conda clean"))
        self.assertIn("export FLORA_TOOLS_DIR=/opt/flora/tools", environment)
        self.assertIn("/opt/flora/tools/bin/bonefish --version", checks)
        self.assertIn("/opt/flora/tools/bin/stringtie-2.2.2-same-start --version", checks)

    def test_binary_release_does_not_stage_runtime_sources(self):
        script = (PROJECT_ROOT / "packaging/build_binary_release.sh").read_text(
            encoding="utf-8"
        )

        self.assertNotIn("PYTHON_RUNTIME_ASSETS=(", script)
        self.assertNotIn("compile_python_assets.py", script)
        self.assertNotIn('"${STAGE_DIR}/scripts"', script)
        runtime = (PROJECT_ROOT / "src/workflow_runtime.rs").read_text(encoding="utf-8")
        self.assertIn('include_bytes!("../run_all.sh")', runtime)
        self.assertIn('include_bytes!("../scripts/report_zh.json")', runtime)
        self.assertIn('include_bytes!("../scripts/report_language.js")', runtime)
        self.assertIn('pyc!("build_report.pyc")', runtime)
        self.assertIn('pyc!("metrics_summary.pyc")', runtime)
        build_script = (PROJECT_ROOT / "build.rs").read_text(encoding="utf-8")
        self.assertIn('"scripts/build_report.py"', build_script)
        self.assertIn('"scripts/metrics_summary.py"', build_script)
        self.assertIn("Python 3.11", build_script)

    def test_runners_require_report_static_assets(self):
        for runner_name in ["run_all.sh", "run_all_mixed_species.sh"]:
            runner = (PROJECT_ROOT / runner_name).read_text(encoding="utf-8")
            self.assertIn('report_template.html', runner)
            self.assertIn('report_zh.json', runner)
            self.assertIn('report_language.js', runner)
            self.assertIn('plotly-2.26.0.min.js', runner)

    def test_glycine_is_integrated_into_flora(self):
        for runner_name in ["run_all.sh", "run_all_mixed_species.sh"]:
            runner = (PROJECT_ROOT / runner_name).read_text(encoding="utf-8")
            self.assertIn('"${FLORA_BIN}" glycine', runner)
            self.assertNotIn("--glycine-bin-dir", runner)
            self.assertNotIn("require_cmd glycine", runner)

    def test_full_workflows_support_parallel_multi_fastq_glycine(self):
        for runner_name in ["run_all.sh", "run_all_mixed_species.sh"]:
            runner = (PROJECT_ROOT / runner_name).read_text(encoding="utf-8")
            self.assertIn("FASTQ_INPUTS=()", runner)
            self.assertIn("GLYCINE_JOBS=10", runner)
            self.assertIn("GLYCINE_THREADS=64", runner)
            self.assertIn("--fastq-dir", runner)
            self.assertIn('"${FASTQ_INPUTS[@]}"', runner)
            self.assertIn('--jobs "${GLYCINE_JOBS}"', runner)
            self.assertIn('--total-threads "${GLYCINE_THREADS}"', runner)

    def test_workflow_thread_defaults_are_resource_conservative(self):
        for runner_name in ["run_all.sh", "run_all_mixed_species.sh"]:
            runner = (PROJECT_ROOT / runner_name).read_text(encoding="utf-8")
            self.assertIn("THREADS=32", runner)
            self.assertIn("CLUSTER_THREADS=16", runner)
            self.assertIn("[--threads 32]", runner)
            self.assertIn("[--cluster-threads 16]", runner)

        rust_main = (PROJECT_ROOT / "src/main.rs").read_text(encoding="utf-8")
        self.assertIn('#[arg(long = "threads", default_value_t = 32)]', rust_main)

        legacy_parser = (PROJECT_ROOT / "args_parser.py").read_text(encoding="utf-8")
        self.assertIn('parser.add_argument("--threads", type=int, default=32)', legacy_parser)

    def test_mixed_python_qc_fallback_accepts_runner_mode_flag(self):
        mixed_qc = (PROJECT_ROOT / "scripts/rna_qc_metrics_mixed.py").read_text(
            encoding="utf-8"
        )
        self.assertIn('"--mixed-species"', mixed_qc)

    def test_mixed_python_dependencies_are_compiled_and_embedded(self):
        runner = (PROJECT_ROOT / "run_all_mixed_species.sh").read_text(
            encoding="utf-8"
        )
        build_script = (PROJECT_ROOT / "build.rs").read_text(encoding="utf-8")
        runtime = (PROJECT_ROOT / "src/workflow_runtime.rs").read_text(
            encoding="utf-8"
        )
        prefix = "for script in "
        script_line = next(
            line for line in runner.splitlines() if line.startswith(prefix)
        )
        script_names = script_line[len(prefix) :].removesuffix("; do").split()

        self.assertGreater(len(script_names), 0)
        for script_name in script_names:
            with self.subTest(script=script_name):
                self.assertTrue((PROJECT_ROOT / "scripts" / script_name).is_file())
                self.assertIn(f'"scripts/{script_name}"', build_script)
                self.assertIn(f'"{script_name}c"', runtime)

    def test_readmes_have_language_switches_and_core_commands(self):
        public_docs = PROJECT_ROOT / "docs" / "repository-templates" / "public"
        english = (public_docs / "README.md").read_text(encoding="utf-8")
        chinese = (public_docs / "README_zh-CN.md").read_text(encoding="utf-8")

        for readme in [english, chinese]:
            self.assertIn("README.md", readme)
            self.assertIn("README_zh-CN.md", readme)
            self.assertIn("conda env create -f environment.yml", readme)
            self.assertIn("./flora \\", readme)
            self.assertIn("./flora mixed \\", readme)
            self.assertIn("metrics_summary.xlsx", readme)
            self.assertIn("--save-intermediate", readme)

        for private_name in ["README.md", "README_zh-CN.md"]:
            private_readme = (PROJECT_ROOT / private_name).read_text(encoding="utf-8")
            self.assertIn("README.md", private_readme)
            self.assertIn("README_zh-CN.md", private_readme)
            self.assertIn("cargo build --release", private_readme)

    def test_environment_uses_python_311_and_scanpy_dependencies(self):
        environment = (PROJECT_ROOT / "environment.yml").read_text(encoding="utf-8")
        runtime_environment = (PROJECT_ROOT / "environment.runtime.yml").read_text(encoding="utf-8")
        requirements = (PROJECT_ROOT / "requirements.txt").read_text(encoding="utf-8")
        english = (PROJECT_ROOT / "README.md").read_text(encoding="utf-8")
        chinese = (PROJECT_ROOT / "README_zh-CN.md").read_text(encoding="utf-8")

        self.assertIn("python>=3.11,<3.12", environment)
        self.assertNotIn("python-gil", environment)
        self.assertIn("- nodefaults", environment)
        for dependency in [
            "scanpy>=1.11,<1.12",
            "numba>=0.66,<0.67",
            "python-igraph",
            "leidenalg",
        ]:
            self.assertIn(f"- {dependency}", environment)
        for dependency in ["scanpy>=1.11,<1.12", "numba>=0.66,<0.67", "igraph", "leidenalg"]:
            self.assertIn(dependency, requirements)
        for readme in [english, chinese]:
            self.assertIn("Python 3.11", readme)
            self.assertNotIn("3.14t", readme)
        self.assertRegex(environment, r"(?m)^\s*- rust(?:[=<>]|\s*$)")
        self.assertNotRegex(environment, r"(?m)^\s*- cargo(?:[=<>]|\s*$)")
        for dependency in ["samtools", "minimap2", "bedtools", "clang", "libclang", "pip"]:
            self.assertIn(f"- {dependency}", environment)
        for dependency in ["samtools", "minimap2", "bedtools", "scanpy>=1.11,<1.12", "pip"]:
            self.assertIn(f"- {dependency}", runtime_environment)
        for setup_dependency in ["make", "c-compiler", "cxx-compiler", "zlib", "bzip2", "liblzma-devel"]:
            self.assertIn(f"- {setup_dependency}", runtime_environment)
        for build_dependency in ["rust", "cmake", "clang", "libclang"]:
            self.assertNotRegex(runtime_environment, rf"(?m)^\s*- {build_dependency}(?:[=<>]|\s*$)")

    def test_large_runtime_data_are_ignored(self):
        gitignore = (PROJECT_ROOT / ".gitignore").read_text(encoding="utf-8")

        for pattern in ["target/", "*.fastq.gz", "*.bam", "report_new/", "report_new_2/", "vendor.zip"]:
            self.assertIn(pattern, gitignore)
        self.assertIn("/glycine/", gitignore)
        self.assertNotIn("\nglycine/", gitignore)

    def test_integrated_glycine_source_is_complete(self):
        for source_name in [
            "args.rs",
            "file_system.rs",
            "identifier.rs",
            "mod.rs",
            "qc.rs",
            "reader.rs",
            "utils.rs",
            "writer.rs",
        ]:
            self.assertTrue(
                (PROJECT_ROOT / "src" / "glycine" / source_name).is_file(),
                source_name,
            )

    def test_flora_package_metadata_are_consistent(self):
        cargo_toml_text = (PROJECT_ROOT / "Cargo.toml").read_text(encoding="utf-8")
        cargo_lock_text = (PROJECT_ROOT / "Cargo.lock").read_text(encoding="utf-8")
        runners = "\n".join(
            (PROJECT_ROOT / name).read_text(encoding="utf-8")
            for name in ["run_all.sh", "run_all_mixed_species.sh"]
        )

        package = re.search(r"(?ms)^\[package\]\n(.*?)(?=^\[)", cargo_toml_text)
        self.assertIsNotNone(package)
        package_text = package.group(1)
        self.assertRegex(package_text, r'(?m)^name = "flora"$')
        version = re.search(r'(?m)^version = "(\d+\.\d+\.\d+)"$', package_text)
        self.assertIsNotNone(version)
        self.assertRegex(
            cargo_toml_text,
            r'(?ms)^\[profile\.release\].*?^strip = "symbols"$',
        )

        locked_versions = []
        for package_block in cargo_lock_text.split("[[package]]")[1:]:
            if re.search(r'(?m)^name = "flora"$', package_block):
                locked_version = re.search(r'(?m)^version = "([^"]+)"$', package_block)
                self.assertIsNotNone(locked_version)
                locked_versions.append(locked_version.group(1))
        self.assertEqual(locked_versions, [version.group(1)])
        self.assertNotIn("StrintRust", runners)


if __name__ == "__main__":
    unittest.main()
