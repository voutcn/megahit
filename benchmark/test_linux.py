import contextlib
import io
import tempfile
import unittest
from pathlib import Path

from benchmark import linux_benchmark as lb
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

    def test_platform_specific_image_tags(self):
        arm_tag = lc.image_tag("linux/arm64")
        amd_tag = lc.image_tag("linux/amd64")
        self.assertNotEqual(arm_tag, amd_tag)
        self.assertTrue(arm_tag.startswith("megahit-linux:"))
        self.assertTrue(amd_tag.startswith("megahit-linux:"))
        with self.assertRaises(ValueError):
            lc.image_tag("linux/ppc64le")
        self.assertIn(arm_tag, lc.docker_build_command("linux/arm64"))
        self.assertIn(amd_tag, lc.docker_build_command("linux/amd64"))
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIn(arm_tag, lc.docker_run_command(Path(tmp), "linux/arm64"))

    def test_linux_platform_artifacts_must_match_requested_platform(self):
        arm_file = "\n".join([
            "/a: ELF 64-bit LSB pie executable, ARM aarch64, version 1 (SYSV)",
            "/b: ELF 64-bit LSB pie executable, ARM aarch64, version 1 (SYSV)",
            "/c: ELF 64-bit LSB pie executable, ARM aarch64, version 1 (SYSV)",
        ])
        lc.verify_linux_platform_artifacts("linux/arm64", "linux/arm64", arm_file, "aarch64")
        with self.assertRaises(ValueError):
            lc.verify_linux_platform_artifacts("linux/arm64", "linux/amd64", arm_file, "aarch64")
        with self.assertRaises(ValueError):
            lc.verify_linux_platform_artifacts("linux/arm64", "linux/arm64", arm_file, "x86_64")
        with self.assertRaises(ValueError):
            lc.verify_linux_platform_artifacts(
                "linux/arm64", "linux/arm64", arm_file.replace("ARM aarch64", "x86-64"), "aarch64"
            )
        with self.assertRaises(ValueError):
            lc.verify_linux_platform_artifacts(
                "linux/arm64", "linux/arm64", "Mach-O", "aarch64"
            )
        amd_file = "/a: ELF 64-bit LSB executable, x86-64\n/b: ELF x86-64\n/c: ELF x86-64"
        lc.verify_linux_platform_artifacts("linux/amd64", "linux/amd64", amd_file, "x86_64")
        with self.assertRaises(ValueError):
            lc.verify_linux_platform_artifacts("linux/amd64", "linux/amd64", amd_file, "aarch64")

    def test_datasets_flag_help_explains_preparation_for_separate_acceptance(self):
        self.assertTrue(hasattr(lc, "build_parser"))
        help_text = lc.build_parser().format_help()
        datasets_help = help_text
        self.assertIn("linux_benchmark.py", datasets_help)
        self.assertIn("prepar", datasets_help.lower())

    def test_dockerfile_and_tool_versions_include_time_binary(self):
        dockerfile = (lc.ROOT / "benchmark/Dockerfile.linux").read_text()
        self.assertIn(" time", dockerfile)
        self.assertIn('"time"', lc.build_script())
        self.assertIn("/usr/bin/time", Path(lb.__file__).read_text())

    def test_untracked_source_provenance_hashes_relevant_files_only(self):
        root = lc.ROOT
        temporary_source = root / "benchmark/_task3_untracked_probe.py"
        self.assertFalse(temporary_source.exists())
        try:
            temporary_source.write_text("# provenance probe\n")
            provenance = lc.source_provenance()
            self.assertIn("benchmark/_task3_untracked_probe.py", provenance["untracked_sources"])
            record = provenance["untracked_source_records"][
                "benchmark/_task3_untracked_probe.py"
            ]
            self.assertEqual(record["bytes"], len("# provenance probe\n"))
            self.assertIn("sha256", record)
            for name in provenance["untracked_sources"]:
                self.assertNotIn("__pycache__", name)
                self.assertNotIn("rust/target", name)
                self.assertFalse(name.startswith("benchmark/data/"))
                self.assertFalse(name.startswith("benchmark/results/"))
                self.assertFalse(name.startswith("benchmark/scratch/"))
                self.assertTrue((root / name).is_file())
        finally:
            temporary_source.unlink(missing_ok=True)


LINUX_TIME_SAMPLE = """	Command being timed: "megahit -1 r1 -2 r2"
	User time (seconds): 120.50
	System time (seconds): 3.25
	Percent of CPU this job got: 2400%
	Elapsed (wall clock) time (h:mm:ss or m:ss): 1:05.25
	Average shared text size (kbytes): 0
	Average unshared data size (kbytes): 0
	Average stack size (kbytes): 0
	Average total size (kbytes): 0
	Maximum resident set size (kbytes): 524288
	Average resident set size (kbytes): 0
	Major (requiring I/O) page faults: 12
	Minor (reclaiming a frame) page faults: 100
	Voluntary context switches: 30
	Involuntary context switches: 40
	Swaps: 0
	File system inputs: 1000
	File system outputs: 2000
	Socket messages sent: 0
	Socket messages received: 0
	Signals delivered: 0
	Page size (bytes): 4096
	Exit status: 0
"""


def write_fake_run(run_dir, final_bytes=b">c1\nACGTACGT\n", quast_bytes=b"Assembly\tm\n# contigs\t1\n"):
    megahit_out = run_dir / "megahit_out"
    contigs = megahit_out / "intermediate_contigs"
    contigs.mkdir(parents=True)
    (contigs / "k21.contigs.fa").write_bytes(final_bytes)
    (contigs / "k21.contigs.fa.info").write_bytes(b"info\n")
    (contigs / "k21.local.fa").write_bytes(b">a\nACGT\n>a\nACGT\n>b\nTTTT\n")
    (megahit_out / "final.contigs.fa").write_bytes(final_bytes)
    if final_bytes is not None:
        (run_dir / "final.contigs.fa").write_bytes(final_bytes)
    if quast_bytes is not None:
        (run_dir / "quast").mkdir(exist_ok=True)
        (run_dir / "quast/report.tsv").write_bytes(quast_bytes)


class LinuxBenchmarkTests(unittest.TestCase):
    def test_parse_linux_time_v_wall_elapsed_and_rss(self):
        parsed = lb.parse_linux_time(LINUX_TIME_SAMPLE)
        self.assertEqual(parsed["wall_seconds"], 65.25)
        self.assertEqual(parsed["user_seconds"], 120.5)
        self.assertEqual(parsed["system_seconds"], 3.25)
        self.assertEqual(parsed["max_rss_bytes"], 524288 * 1024)
        self.assertEqual(parsed["exit_status"], 0)
        hours = LINUX_TIME_SAMPLE.replace("1:05.25", "1:02:03.50")
        self.assertEqual(lb.parse_linux_time(hours)["wall_seconds"], 3723.5)
        with self.assertRaises(ValueError):
            lb.parse_linux_time(LINUX_TIME_SAMPLE.replace("Maximum resident set size (kbytes): 524288", ""))
        with self.assertRaises(ValueError):
            lb.parse_linux_time(LINUX_TIME_SAMPLE.replace("Elapsed (wall clock) time (h:mm:ss or m:ss): 1:05.25", ""))

    def test_parse_linux_time_requires_exit_status(self):
        without_status = LINUX_TIME_SAMPLE.replace("\tExit status: 0\n", "")
        self.assertNotIn("Exit status", without_status)
        with self.assertRaises(ValueError) as raised:
            lb.parse_linux_time(without_status)
        self.assertEqual(str(raised.exception), "missing Linux exit status")
        nonzero = LINUX_TIME_SAMPLE.replace("Exit status: 0", "Exit status: 2")
        self.assertEqual(lb.parse_linux_time(nonzero)["exit_status"], 2)

    def test_host_container_path_mapping_precedence_and_roundtrip(self):
        run_root = (lc.ROOT / "benchmark/results/linux-map-probe").resolve()
        inside_run = run_root / "staph_aureus/linux-rust-1/megahit_out"
        mapped = lb.host_to_container_path(inside_run, run_root)
        self.assertTrue(mapped.startswith("/out/"))
        self.assertEqual(mapped, "/out/staph_aureus/linux-rust-1/megahit_out")
        self.assertEqual(lb.container_to_host_path(mapped, run_root), inside_run)

        inside_src = lc.ROOT / "benchmark/data/staph_aureus/reads.fastq"
        mapped_src = lb.host_to_container_path(inside_src, run_root)
        self.assertTrue(mapped_src.startswith("/src/"))
        self.assertEqual(lb.container_to_host_path(mapped_src, run_root), inside_src)
        with self.assertRaises(ValueError):
            lb.host_to_container_path(Path("/etc/passwd"), run_root)
        with self.assertRaises(ValueError):
            lb.container_to_host_path("/etc/passwd", run_root)

    def test_assembly_arguments_identical_fixed_settings(self):
        self.assertEqual(lb.THREADS, 24)
        self.assertEqual(lb.MEMORY_BYTES, 64 * 1024**3)
        args = lb.assembly_arguments(
            "/in/r1.fq", "/in/r2.fq", "/out/megahit_out", "/out/scratch", "21,29,39,59,79,99,119"
        )
        self.assertEqual(args[args.index("--min-count") + 1], "2")
        self.assertEqual(args[args.index("--min-contig-len") + 1], "200")
        self.assertEqual(args[args.index("--mem-flag") + 1], "2")
        self.assertEqual(args[args.index("-m") + 1], str(64 * 1024**3))
        self.assertEqual(args[args.index("--k-list") + 1], "21,29,39,59,79,99,119")
        self.assertEqual(args[args.index("-t") + 1], "24")
        self.assertEqual(args[args.index("-1") + 1], "/in/r1.fq")
        self.assertEqual(args[args.index("-2") + 1], "/in/r2.fq")

    def test_linux_docker_command_has_no_socket_and_maps_mounts(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_root = Path(tmp).resolve() / "runs"
            run_root.mkdir()
            command = lb.docker_benchmark_command(run_root, "linux/arm64", ["echo", "ok"])
        joined = " ".join(command)
        self.assertIn("--platform=linux/arm64", command)
        self.assertIn(lc.image_tag("linux/arm64"), command)
        self.assertNotIn("docker.sock", joined)
        self.assertTrue(any("dst=/src,readonly" in part for part in command))
        self.assertTrue(any(f"src={run_root},dst=/out" in part for part in command))
        self.assertEqual(command[-2:], ["echo", "ok"])

    def _runs_fixture(self, root):
        labels = lb.REQUIRED_RUN_LABELS
        runs = {}
        for index, label in enumerate(labels):
            run_dir = root / label
            write_fake_run(run_dir)
            # Reorder local.fa records in run 1 so multiset comparison is exercised.
            if index == 1:
                (run_dir / "megahit_out/intermediate_contigs/k21.local.fa").write_bytes(
                    b">b\nTTTT\n>a\nACGT\n>a\nACGT\n"
                )
            write_metrics = {"wall_seconds": 1000.0 if index else 1.0}
            (run_dir / "metrics.json").write_text(
                __import__("json").dumps(write_metrics)
            )
            runs[label] = run_dir
        return runs

    def test_compare_acceptance_runs_identical_and_no_speed_gate(self):
        with tempfile.TemporaryDirectory() as tmp:
            runs = self._runs_fixture(Path(tmp))
            result = lb.compare_acceptance_runs(runs)
            self.assertEqual(result["final_sha256"], __import__("hashlib").sha256(b">c1\nACGTACGT\n").hexdigest())
            self.assertEqual(len(result["runs"]), 5)

    def test_compare_acceptance_runs_rejects_mismatch_missing_and_empty(self):
        labels = lb.REQUIRED_RUN_LABELS
        cases = (
            "final_mismatch",
            "quast_mismatch",
            "missing_final",
            "empty_final_bytes",
            "zero_sequence_final",
            "missing_quast",
            "empty_quast",
            "stable_intermediate",
            "local_duplicate_lost",
        )
        for case in cases:
            with self.subTest(case=case), tempfile.TemporaryDirectory() as tmp:
                runs = self._runs_fixture(Path(tmp))
                target = runs[labels[3]]
                if case == "final_mismatch":
                    (target / "final.contigs.fa").write_bytes(b">other\nTTTT\n")
                elif case == "quast_mismatch":
                    (target / "quast/report.tsv").write_bytes(b"Assembly\tother\n")
                elif case == "missing_final":
                    (target / "final.contigs.fa").unlink()
                    (target / "megahit_out/final.contigs.fa").unlink()
                elif case == "empty_final_bytes":
                    (target / "final.contigs.fa").write_bytes(b"")
                elif case == "zero_sequence_final":
                    (target / "final.contigs.fa").write_bytes(b"\n")
                elif case == "missing_quast":
                    (target / "quast/report.tsv").unlink()
                elif case == "empty_quast":
                    (target / "quast/report.tsv").write_bytes(b"")
                elif case == "stable_intermediate":
                    (target / "megahit_out/intermediate_contigs/k21.contigs.fa").write_bytes(b"different")
                elif case == "local_duplicate_lost":
                    (target / "megahit_out/intermediate_contigs/k21.local.fa").write_bytes(
                        b">a\nACGT\n>b\nTTTT\n"
                    )
                with self.assertRaises(ValueError):
                    lb.compare_acceptance_runs(runs)

    def test_fresh_output_and_scratch_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            occupied = root / "occupied"
            occupied.mkdir()
            (occupied / "stale.txt").write_text("old")
            with self.assertRaises(ValueError):
                lb.ensure_fresh_output_directory(occupied)
            fresh = root / "fresh"
            lb.ensure_fresh_output_directory(fresh)
            self.assertTrue(fresh.is_dir())
            self.assertEqual(lb.parse_args(["--run-set", "r"]).platform, "linux/arm64")
            self.assertEqual(
                lb.parse_args(["--run-set", "r", "--platform", "linux/amd64"]).platform,
                "linux/amd64",
            )
            with self.assertRaises(SystemExit):
                with contextlib.redirect_stderr(io.StringIO()):
                    lb.parse_args([])

    def _clean_source_prov(self):
        return {
            "git_commit": "a" * 40,
            "source_diff_sha256": "b" * 64,
            "tracked_tree_clean": True,
            "untracked_sources": [],
            "untracked_source_records": {},
        }

    def test_source_provenance_rejects_untracked_sources_initially(self):
        clean = self._clean_source_prov()
        lb.verify_initial_source_provenance(clean)
        with_untracked = {
            **clean,
            "untracked_sources": ["rust/src/untracked_helper.rs"],
            "untracked_source_records": {
                "rust/src/untracked_helper.rs": {
                    "path": "rust/src/untracked_helper.rs",
                    "bytes": 10,
                    "sha256": "c" * 64,
                }
            },
        }
        with self.assertRaisesRegex(ValueError, "untracked"):
            lb.verify_initial_source_provenance(with_untracked)
        with self.assertRaises(ValueError):
            lb.verify_initial_source_provenance(
                {**clean, "tracked_tree_clean": False}
            )

    def test_after_linux_provenance_requires_unchanged_commit_diff_and_untracked(self):
        before = self._clean_source_prov()
        lb.verify_unchanged_source_provenance(before, dict(before))
        mutations = [
            {**before, "tracked_tree_clean": False},
            {**before, "source_diff_sha256": "d" * 64},
            {**before, "git_commit": "e" * 40},
            {
                **before,
                "untracked_sources": ["benchmark/untracked_gen.py"],
                "untracked_source_records": {
                    "benchmark/untracked_gen.py": {
                        "path": "benchmark/untracked_gen.py",
                        "bytes": 5,
                        "sha256": "f" * 64,
                    }
                },
            },
            {
                **before,
                "untracked_source_records": {
                    "stray.py": {"path": "stray.py", "bytes": 1, "sha256": "0" * 64}
                },
            },
        ]
        for index, after in enumerate(mutations):
            with self.subTest(index=index), self.assertRaises(ValueError):
                lb.verify_unchanged_source_provenance(before, after)

    def test_execute_rejects_untracked_sources_before_preparation(self):
        from unittest import mock

        dirty_untracked = {
            **self._clean_source_prov(),
            "untracked_sources": ["benchmark/extra_input.py"],
            "untracked_source_records": {},
        }
        def forbid_call(*args, **kwargs):
            raise AssertionError("execute progressed past untracked-source guard")

        with tempfile.TemporaryDirectory() as tmp:
            with mock.patch.object(lb, "RESULTS_DIR", Path(tmp)), \
                mock.patch.object(lb.lc, "source_provenance", return_value=dirty_untracked), \
                mock.patch.object(lb, "prepare_extended", side_effect=forbid_call) as prepare_mock, \
                mock.patch.object(lb, "ensure_quast", side_effect=forbid_call), \
                mock.patch.object(lb, "build_linux_binaries", side_effect=forbid_call):
                with self.assertRaisesRegex(ValueError, "untracked"):
                    lb.execute("untracked-rejection-probe", "linux/arm64")
                prepare_mock.assert_not_called()

    def test_readme_continue_fallback_matches_driver_behavior(self):
        text = (lc.ROOT / "README.md").read_text()
        section = text.split("Native Rust implementation", 1)[1].split("\nUsage\n-----", 1)[0]
        normalized = " ".join(section.split()).lower()
        self.assertIn("only when `out/options.json` is missing", normalized)
        self.assertIn("`out/options.json` exists", normalized)
        self.assertIn("`out/checkpoints.txt` does not", normalized)
        self.assertIn("saved options are loaded", normalized)
        self.assertIn("checkpoint log starts empty", normalized)


class ExtendedDocumentationTests(unittest.TestCase):
    def test_root_readme_documents_native_rust_and_preserves_cpp(self):
        text = (lc.ROOT / "README.md").read_text()
        for original in (
            "conda install -c bioconda megahit",
            "guix install megahit",
            "vout/megahit",
            "git submodule update --init",
            "make simple_test",
            "os.mkfifo",
        ):
            self.assertIn(original, text)
        self.assertIn("Native Rust implementation", text)
        section = text.split("Native Rust implementation", 1)[1].split("\nUsage\n-----", 1)[0]
        for required in (
            "cargo install --path rust --locked",
            "megahit_core",
            "target-cpu=native",
            "portable",
            "-1 ",
            "--12",
            "-r ",
            "--k-list",
            "--min-count",
            "--min-contig-len",
            "--mem-flag",
            "-m ",
            "-t ",
            "--continue",
            "docker",
            "cargo test",
            "benchmark/prepare_tools.sh",
            "benchmark/prepare_extended.py",
            "benchmark/linux_check.py",
            "benchmark/linux_benchmark.py",
            "gzip",
            "bzip2",
            "named pipe",
        ):
            self.assertIn(required, section, required)
        self.assertTrue("stream" in section.lower())
        self.assertTrue("together" in section.lower() or "sibling" in section.lower())
        self.assertNotIn("2×", section)
        self.assertNotIn("2x", section.lower())
        self.assertNotIn("amd64", section.lower())

    def test_benchmark_readme_documents_extended_tools_sources_and_policy(self):
        text = (lc.ROOT / "benchmark/README.md").read_text()
        for required in (
            "benchmark/prepare_tools.sh",
            "benchmark/prepare_extended.py",
            "benchmark/linux_check.py",
            "benchmark/linux_benchmark.py",
            "--run-set",
            "extended_datasets.json",
            "extended_provenance.json",
            "4a68891bdb8dbf0fea87aaa5652e415d",
            "aef767e45a43ea2375af84b9b0a2382d",
            "991e077585099f2f357e6256f242f085",
            "56c224ca6c1d094444ef5582233523bc",
            "linux/arm64",
            "linux_benchmark.py --run-set NAME",
            "results/extended-linux-acceptance-2/REPORT.md",
            "byte-for-byte",
            "multisets",
            "third-party",
            "gzip",
            "bzip2",
        ):
            self.assertIn(required, text, required)
        self.assertIn("named pipe", text.lower())
        self.assertNotIn("2× speed target achieved", text)

    def test_changelog_unreleased_entry_without_2x_claim(self):
        text = (lc.ROOT / "CHANGELOG.md").read_text()
        self.assertIn("Unreleased", text)
        unreleased = text.split("### 1.2.9", 1)[0]
        self.assertIn("Rust", unreleased)
        self.assertIn("Linux", unreleased)
        self.assertNotIn("2×", unreleased)
        self.assertNotIn("2x", unreleased.lower())
        self.assertIn("### 1.2.9 / 2019-10-13", text)


if __name__ == "__main__":
    unittest.main()
