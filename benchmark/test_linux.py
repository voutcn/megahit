import tempfile
import unittest
from pathlib import Path

from benchmark import linux_check as lc
from benchmark.rust_benchmark import compare_intermediates


class LinuxToolingTests(unittest.TestCase):
    def test_pinned_image_installs_siblings_and_bundled_test_data(self):
        text = (lc.ROOT / "benchmark/Dockerfile.linux").read_text()
        self.assertIn(f"FROM {lc.PINNED_IMAGE}", text)
        for package in ("cmake", "g++", "python3", "zlib1g-dev", "libbz2-dev", "gzip", "bzip2"):
            self.assertIn(package, text)
        self.assertIn("cargo install", text)
        self.assertIn("--locked", text)
        self.assertIn("/opt/megahit/bin", text)
        self.assertIn("/opt/megahit/share/megahit/test_data", text)
        self.assertNotIn("COPY .", text)

    def test_prepare_script_builds_image_and_runs_smoke_without_host_install_or_push(self):
        text = (lc.ROOT / "benchmark/prepare_tools.sh").read_text()
        self.assertIn("docker build", text)
        self.assertIn("megahit --test", text)
        self.assertIn("docker info", text)
        self.assertNotIn("docker push", text)
        self.assertNotIn("sudo", text)
        self.assertNotIn("apt-get", text)

    def test_platform_selection_defaults_to_native_arm64(self):
        self.assertEqual(lc.parse_args([]).platform, "linux/arm64")
        self.assertEqual(lc.parse_args(["--platform", "linux/amd64"]).platform, "linux/amd64")
        with self.assertRaises(SystemExit):
            lc.parse_args(["--platform", "linux/ppc64le"])

    def test_readonly_source_and_isolated_writable_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            command = lc.docker_run_command(Path(tmp), "linux/arm64", "true")
        self.assertIn("--platform=linux/arm64", command)
        self.assertTrue(any("type=bind" in argument for argument in command))
        self.assertTrue(any("readonly" in argument for argument in command))
        self.assertTrue(any(f"src={lc.ROOT}" in argument for argument in command))
        self.assertTrue(any("dst=/src" in argument for argument in command))
        resolved_tmp = Path(tmp).resolve()
        self.assertTrue(any(f"src={resolved_tmp}" in argument for argument in command))
        self.assertTrue(any("dst=/out" in argument for argument in command))

    def test_linux_cpp_output_is_mounted_over_host_release(self):
        with tempfile.TemporaryDirectory() as tmp:
            command = lc.docker_run_command(Path(tmp), "linux/arm64", "true")
            cpp_release = Path(tmp).resolve() / "cpp-release"
        self.assertIn(
            f"type=bind,src={cpp_release},dst=/src/release,readonly", command
        )

    def test_cpp_build_precedes_locked_cargo_tests(self):
        script = lc.build_script()
        self.assertLess(
            script.index("cmake --build /out/cpp-release --parallel"),
            script.index("cargo test"),
        )

    def test_fixed_environment_and_native_release_flags(self):
        environment = lc.linux_environment()
        self.assertEqual(environment["LC_ALL"], "C")
        self.assertEqual(environment["TZ"], "UTC")
        self.assertEqual(environment["PYTHONHASHSEED"], "0")
        self.assertEqual(environment["RUSTFLAGS"], "-C target-cpu=native")
        self.assertEqual(environment["CARGO_PROFILE_RELEASE_LTO"], "thin")
        self.assertEqual(environment["CARGO_PROFILE_RELEASE_CODEGEN_UNITS"], "1")

    def test_build_script_cleans_before_creating_cargo_target(self):
        script = lc.build_script()
        self.assertLess(
            script.index("cargo clean"), script.index("mkdir -p /out/rust-target")
        )

    def test_build_script_cleans_builds_and_checks_cpp_rust_and_compressed_inputs(self):
        script = lc.build_script()
        self.assertIn("cargo clean", script)
        self.assertIn("cargo test", script)
        self.assertIn("--locked", script)
        self.assertIn("--release", script)
        self.assertIn("g++", script)
        self.assertNotIn("-mcpu=apple-m3", script)
        self.assertIn("simple_test", script)
        self.assertIn("test_data", script)
        self.assertIn("rust-test-1", script)
        self.assertIn("rust-test-2", script)
        self.assertIn("final.contigs.fa", script)
        self.assertTrue(callable(lc.compare_intermediates))
        self.assertIn("gzip -t", script)
        self.assertIn("bzip2 -t", script)
        self.assertIn("ldd", script)

    def test_repeated_rust_runs_use_comparison_output_layout(self):
        script = lc.build_script()
        self.assertIn("-o /out/rust-test-1/megahit_out", script)
        self.assertIn("-o /out/rust-test-2/megahit_out", script)
        self.assertIn(
            "cmp /out/rust-test-1/megahit_out/final.contigs.fa "
            "/out/rust-test-2/megahit_out/final.contigs.fa",
            script,
        )

    def test_cpp_simple_test_data_is_visible_from_isolated_build_parent(self):
        self.assertIn("ln -sfn /src/test_data /out/test_data", lc.build_script())

    def test_tool_versions_capture_compressor_help_on_stderr(self):
        self.assertIn("stderr=subprocess.STDOUT", lc.build_script())

    def test_dockerignore_excludes_generated_secret_and_host_payloads(self):
        text = (lc.ROOT / ".dockerignore").read_text()
        for pattern in (
            ".git",
            "**/target",
            "build",
            "release",
            "benchmark/data",
            "benchmark/results",
            "benchmark/scratch",
            "**/__pycache__",
            ".env",
            "**/.env",
        ):
            self.assertIn(pattern, text)
        self.assertFalse(any(line.startswith("!") for line in text.splitlines()))

    def test_source_provenance_records_revision_and_untracked_sources(self):
        provenance = lc.source_provenance()
        self.assertEqual(len(provenance["git_commit"]), 40)
        self.assertIn("source_diff_sha256", provenance)
        self.assertIn("untracked_sources", provenance)

    def test_local_bubble_comparison_preserves_duplicates_and_ignores_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            runs = [root / "first", root / "second"]
            records = [b">a\nACGT\n", b">a\nACGT\n", b">b\nTTTT\n"]
            for index, run in enumerate(runs):
                directory = run / "megahit_out/intermediate_contigs"
                directory.mkdir(parents=True)
                (directory / "stable.bin").write_bytes(b"stable")
                ordered = records if index == 0 else [records[2], records[0], records[1]]
                (directory / "k21.local.fa").write_bytes(b"".join(ordered))
            self.assertEqual(compare_intermediates(*runs), 2)
            (runs[1] / "megahit_out/intermediate_contigs/k21.local.fa").write_bytes(
                b"".join([records[2], records[0]])
            )
            with self.assertRaisesRegex(ValueError, "decoded record multiset"):
                compare_intermediates(*runs)


if __name__ == "__main__":
    unittest.main()
