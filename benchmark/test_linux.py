import contextlib
import io
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from benchmark import benchmark as bh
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

    def test_linux_checks_prepare_oracle_and_reject_changes_after_build(self):
        before = {
            "commit": "e2342251cadbe1f4a20b671a9794a6ec09931e4e",
            "url": "https://github.com/voutcn/megahit.git",
            "source_dir": str(lc.ROOT / "benchmark/tools/megahit-cpp"),
            "patch_sha256": "a" * 64,
            "effective_diff_sha256": "a" * 64,
        }
        changed = {**before, "effective_diff_sha256": "b" * 64}
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(lc, "prepare_oracle_source", create=True,
                                  return_value=before) as prepare_source, \
                mock.patch.object(lc, "oracle_provenance", create=True,
                                  return_value=changed), \
                mock.patch.object(lc, "run_checked") as run_checked:
            with self.assertRaisesRegex(ValueError, "oracle changed"):
                lc.run_linux_checks(output_dir=Path(tmp))
            prepare_source.assert_called_once_with()
            self.assertEqual(run_checked.call_count, 2)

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
            "oracle": {
                "commit": "e2342251cadbe1f4a20b671a9794a6ec09931e4e",
                "url": "https://github.com/voutcn/megahit.git",
                "source_dir": str(lc.ROOT / "benchmark/tools/megahit-cpp"),
                "patch_sha256": "c" * 64,
                "effective_diff_sha256": "c" * 64,
            },
        }

    def test_source_provenance_rejects_untracked_sources_initially(self):
        clean = self._clean_source_prov()
        lb.verify_initial_source_provenance(clean)
        without_oracle = {key: value for key, value in clean.items() if key != "oracle"}
        with self.assertRaisesRegex(ValueError, "oracle provenance"):
            lb.verify_initial_source_provenance(without_oracle)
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
                "oracle": {**before["oracle"], "effective_diff_sha256": "f" * 64},
            },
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
                mock.patch.object(lb.lc, "prepare_oracle_source", create=True,
                                  return_value=dirty_untracked["oracle"]), \
                mock.patch.object(lb.lc, "source_provenance", return_value=dirty_untracked), \
                mock.patch.object(lb, "prepare_extended", side_effect=forbid_call) as prepare_mock, \
                mock.patch.object(lb, "ensure_quast", side_effect=forbid_call), \
                mock.patch.object(lb, "build_linux_binaries", side_effect=forbid_call):
                with self.assertRaisesRegex(ValueError, "untracked"):
                    lb.execute("untracked-rejection-probe", "linux/arm64")
                prepare_mock.assert_not_called()

    def test_execute_rejects_oracle_changes_after_linux_build(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            first = tmp / "first.fastq"
            second = tmp / "second.fastq"
            reference_archive = tmp / "reference.fna.gz"
            reference = tmp / "reference.fna"
            for path, content in (
                (first, b"forward\n"),
                (second, b"reverse\n"),
                (reference_archive, b"compressed reference\n"),
                (reference, b">ref\nACGT\n"),
            ):
                path.write_bytes(content)
            manifest = {"staph_aureus": {"accession": "USA300_TCH1516", "k_list": "21"}}
            manifest_path = tmp / "extended_datasets.json"
            manifest_path.write_text(json.dumps(manifest))
            provenance = {
                "manifest_sha256": bh.sha256_file(manifest_path),
                "datasets": {
                    "staph_aureus": {
                        "reads": {
                            "forward": bh.file_record(first),
                            "reverse": bh.file_record(second),
                        },
                        "reference": {
                            **bh.file_record(reference_archive),
                            "decompressed": bh.file_record(reference),
                        },
                    },
                },
            }
            provenance_path = tmp / "extended_provenance.json"
            provenance_path.write_text(json.dumps(provenance))
            before = self._clean_source_prov()
            changed = {
                **before,
                "oracle": {**before["oracle"], "effective_diff_sha256": "f" * 64},
            }

            def unexpected_macos_build(*args):
                raise AssertionError("oracle mutation was not rejected")

            with mock.patch.object(lb, "RESULTS_DIR", tmp), \
                    mock.patch.object(lb, "EXTENDED_MANIFEST_PATH", manifest_path), \
                    mock.patch.object(lb, "EXTENDED_PROVENANCE_PATH", provenance_path), \
                    mock.patch.object(lb, "prepare_extended"), \
                    mock.patch.object(lb, "ensure_quast"), \
                    mock.patch.object(lb, "build_linux_binaries", return_value={}) as build_linux, \
                    mock.patch.object(lb, "build_macos_rust", side_effect=unexpected_macos_build), \
                    mock.patch.object(lb.lc, "prepare_oracle_source", create=True,
                                      return_value=before["oracle"]) as prepare_source, \
                    mock.patch.object(lb.lc, "source_provenance",
                                      side_effect=[before, changed]):
                with self.assertRaisesRegex(ValueError, "oracle changed"):
                    lb.execute("oracle-mutation-probe", "linux/arm64")
                prepare_source.assert_called_once_with()
                build_linux.assert_called_once()

    def test_readme_continue_fallback_matches_driver_behavior(self):
        text = (lc.ROOT / "README.md").read_text()
        normalized = " ".join(text.split()).lower()
        self.assertIn("only when `out/options.json` is missing", normalized)
        self.assertIn("`out/options.json` exists", normalized)
        self.assertIn("`out/checkpoints.txt` does not", normalized)
        self.assertIn("saved options are loaded", normalized)
        self.assertIn("checkpoint log starts empty", normalized)


class ExtendedDocumentationTests(unittest.TestCase):
    def test_root_readme_is_rust_focused_with_correctness_and_performance_evidence(self):
        text = (lc.ROOT / "README.md").read_text()
        for legacy in (
            "conda install -c bioconda megahit",
            "guix install megahit",
            "vout/megahit",
            "git submodule update --init",
            "make simple_test",
            "os.mkfifo",
            "MEGAHIT-1.2.9",
        ):
            self.assertNotIn(legacy, text)
        for required in (
            "[RUST.md](RUST.md)",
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
            "Byte-identical",
            "Performance",
            "fea4a3f21020be5834b1f1e3b600827e346fa1b4",
            "docs-native-fea4a3f",
            "pre-push-fea4a3f21020-1798609023220053000",
            "3b06868cc3a91e17eeb1007fccef1e3604b3b75fd2db56f8428fe9e422567d74",
            "126e354bac2920c3747d89d1fb1c685099204bff0b3a249dc95d8038b664e28b",
            "c01989b8431daba80ce92e17b3f27032c7079039bfa2fa6fbbcdcc9fdd2f1a33",
            "3a5845c318bfc1be2afd35bd4b731406a3b03676eb9a74f715b982052a7b2848",
            "8dbfc39533d96aaf2eef0dbd84338ff6e2971beb8acb0719a3c38619ec7f944b",
            "6f518c9911a63b018ad378410f57af27133435d54a7cae14fc48e9b32d086291",
            "f501aebf07842567723672980684914871f5267cbd9fa03b240156b41cd08826",
            "a2a76cb7ac77798454abf71727c6c561a1562ca5b23117ce4fead4cd473ae361",
            "Rust/C++",
            "Peak RSS",
            "15–255",
            "at most 28",
        ):
            self.assertIn(required, text, required)
        self.assertIn("stream", text.lower())
        self.assertIn("sibling", text.lower())
        self.assertIn("2×", text)
        self.assertIn("unmet", text.lower())
        self.assertIn("amd64", text.lower())
        self.assertNotIn("NATIVE_PERFORMANCE_TABLE", text)

    def test_rust_guide_covers_implementation_and_reproduction(self):
        text = (lc.ROOT / "RUST.md").read_text()
        for required in (
            "megahit_core",
            "rayon",
            "serde_json",
            "buildlib",
            "read2sdbg",
            "seq2sdbg",
            "iterate",
            "assemble",
            "local",
            "Kmer",
            "SdBG",
            "ForwardLookup",
            "options.json",
            "checkpoints.txt",
            "final.contigs.fa",
            "record multisets",
            "memory",
            "checkpoint",
            "Docker",
            "linux/arm64",
            "target-cpu=native",
            "2×",
            "unmet",
        ):
            self.assertIn(required, text, required)

    def test_rust_guide_distinguishes_default_and_one_pass_first_graph(self):
        text = (lc.ROOT / "RUST.md").read_text()
        self.assertIn("run count followed by seq2sdbg by default", text)
        self.assertIn("read2sdbg directly when --kmin-1pass", text)
        self.assertIn("--min-count 1", text)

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


FAKE_RUNNER_TEMPLATE = r'''#!__PYTHON__
import json
import os
import subprocess
import sys
from pathlib import Path

log_path = Path(sys.argv[1])
cmd = sys.argv[2:]
state_log = os.environ["PRE_PUSH_FAKE_LOG"]

with open(state_log, "a", encoding="utf-8") as handle:
    handle.write(json.dumps(cmd) + "\n")

if cmd and cmd[0] == "git":
    proc = subprocess.run(cmd, capture_output=True, text=True)
    log_path.write_text(proc.stdout + proc.stderr)
    sys.exit(proc.returncode)

fail_marker = os.environ.get("PRE_PUSH_FAKE_FAIL", "")
if fail_marker and fail_marker in " ".join(cmd):
    log_path.write_text("injected failure for " + fail_marker + "\n")
    sys.exit(7)


def touch_exe(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"fake executable\n")
    path.chmod(0o755)


if cmd and cmd[0] == "cmake":
    bdir = None
    if "-B" in cmd:
        bdir = Path(cmd[cmd.index("-B") + 1])
    elif "--build" in cmd:
        bdir = Path(cmd[cmd.index("--build") + 1])
    if bdir is not None and "--target" not in cmd:
        for name in ("megahit", "megahit_core", "megahit_core_popcnt", "megahit_core_no_hw_accel"):
            touch_exe(bdir / name)
        flags = bdir / "CMakeFiles/megahit_core.dir"
        flags.mkdir(parents=True, exist_ok=True)
        (flags / "flags.make").write_text("CXX_FLAGS = -O3 -DNDEBUG -mcpu=native -march=native\n")
    log_path.write_text("cmake ok: " + " ".join(cmd) + "\n")
elif cmd and cmd[0] == "cargo" and "build" in cmd:
    target = Path(cmd[cmd.index("--target-dir") + 1])
    for name in ("megahit", "megahit_core"):
        touch_exe(target / "release" / name)
    log_path.write_text("cargo build ok\n")
elif cmd and cmd[0] == "file":
    token = "Mach-O 64-bit executable arm64" if sys.platform == "darwin" else "ELF 64-bit LSB pie executable"
    log_path.write_text("".join(f"{arg}: {token}\n" for arg in cmd[1:]))
elif cmd and cmd[0] == "otool":
    log_path.write_text("\n".join(f"{arg}:\n\t/usr/lib/libSystem.B.dylib" for arg in cmd[1:]) + "\n")
elif cmd and cmd[0] == "ldd":
    log_path.write_text("libz.so.1 => /lib/libz.so.1 (0x0000)\n")
else:
    log_path.write_text("ok: " + " ".join(cmd) + "\n")
'''


class PrePushOrchestrationTests(unittest.TestCase):
    REAL_SCRIPT = Path(__file__).resolve().with_name("pre_push.sh")

    def _make_fixture(self, base):
        outer = Path(base)
        root = outer / "repo"
        (root / "benchmark").mkdir(parents=True)
        (root / "rust/src").mkdir(parents=True)
        (root / "release").mkdir()
        (root / "test_data").mkdir()
        (root / "test_data/r1.il.fa.gz").write_bytes(b"bundled")
        script = root / "benchmark/pre_push.sh"
        script.write_bytes(self.REAL_SCRIPT.read_bytes())
        script.chmod(0o755)
        (root / "rust/src/lib.rs").write_text("pub fn x() {}\n")
        (root / ".gitignore").write_text(
            "build/\nrelease/\nbenchmark/data/\nbenchmark/results/\nbenchmark/scratch/\n"
            "benchmark/tools/\n__pycache__/\n*.pyc\n"
        )
        subprocess.run(["git", "init", "-q"], cwd=root, check=True)
        subprocess.run(["git", "config", "user.email", "test@example.com"], cwd=root, check=True)
        subprocess.run(["git", "config", "user.name", "Test"], cwd=root, check=True)
        subprocess.run(["git", "add", "."], cwd=root, check=True)
        subprocess.run(["git", "commit", "-qm", "base"], cwd=root, check=True)

        runner = outer / "fake_runner.py"
        runner.write_text(FAKE_RUNNER_TEMPLATE.replace("__PYTHON__", sys.executable))
        runner.chmod(0o755)
        fake_log = outer / "fake-commands.jsonl"
        git_log = outer / "git-commands.jsonl"

        git_bin_dir = outer / "bin"
        git_bin_dir.mkdir()
        real_git = shutil.which("git")
        git_shim = git_bin_dir / "git"
        git_shim.write_text(
            f"#!{sys.executable}\n"
            "import json, os, sys\n"
            f"open({str(git_log)!r}, 'a').write(json.dumps(sys.argv[1:]) + '\\n')\n"
            "if sys.argv[1:2] == ['push'] or (sys.argv[1:2] and 'push' in sys.argv[1:]):\n"
            "    sys.exit(99)\n"
            f"os.execv({real_git!r}, [{real_git!r}] + sys.argv[1:])\n"
        )
        git_shim.chmod(0o755)
        return root, runner, fake_log, git_log, git_bin_dir

    def _run_pre_push(self, fixture, args, extra_env=None):
        root, runner, fake_log, git_log, git_bin_dir = fixture
        env = os.environ.copy()
        env["PATH"] = str(git_bin_dir) + os.pathsep + env.get("PATH", "")
        env["MEGAHIT_PRE_PUSH_FAKE_RUNNER"] = str(runner)
        env["PRE_PUSH_FAKE_LOG"] = str(fake_log)
        if extra_env:
            env.update(extra_env)
        return subprocess.run(
            ["bash", "benchmark/pre_push.sh", *args],
            cwd=root,
            env=env,
            text=True,
            capture_output=True,
        )

    @staticmethod
    def _logged_commands(fake_log):
        if not fake_log.exists():
            return []
        return [json.loads(line) for line in fake_log.read_text().splitlines() if line]

    def _assert_no_push_or_speed_test(self, commands, git_log):
        for cmd in commands:
            joined = " ".join(cmd)
            self.assertNotIn("--ignored", cmd)
            self.assertNotIn("--include-ignored", cmd)
            self.assertNotIn("real_datasets_match_accepted_cpp_baseline_and_speed_gate", joined)
        git_cmds = [json.loads(line) for line in git_log.read_text().splitlines()] if git_log.exists() else []
        for cmd in git_cmds:
            self.assertNotIn("push", cmd)

    def test_default_prepares_managed_oracle_and_runs_complete_host_suites(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self._make_fixture(tmp)
            root = fixture[0]
            completed = self._run_pre_push(fixture, [])
            self.assertEqual(completed.returncode, 0, completed.stderr + completed.stdout)
            commands = self._logged_commands(fixture[2])
            self._assert_no_push_or_speed_test(commands, fixture[3])

            git_diffs = [c for c in commands if c[:2] == ["git", "diff"] and "--check" in c]
            self.assertTrue(any("--cached" in c for c in git_diffs), git_diffs)
            self.assertTrue(any("--cached" not in c for c in git_diffs), git_diffs)
            self.assertTrue(any(c[:1] == ["cargo"] and "fmt" in c and "--check" in c for c in commands))
            self.assertTrue(any(c[:1] == ["cargo"] and "test" in c and "--locked" in c for c in commands))
            self.assertTrue(
                any("unittest" in c and "discover" in c and "benchmark" in c for c in commands),
                f"missing unittest discovery: {commands}",
            )

            configure = [c for c in commands if c[:1] == ["cmake"] and "-S" in c]
            self.assertTrue(configure, commands)
            conf = configure[-1]
            self.assertIn("-DCMAKE_BUILD_TYPE=Release", conf)
            self.assertTrue(any("-mcpu=native" in x or "-march=native" in x for x in conf), conf)
            bdir = Path(conf[conf.index("-B") + 1])
            self.assertTrue(str(bdir).startswith(str((root / "build/pre-push").resolve())) or str(bdir).startswith(str(root / "build/pre-push")), bdir)
            self.assertTrue((bdir.parent / "test_data").is_symlink(), "test_data symlink missing")

            simple_tests = [c for c in commands if "simple_test" in c]
            self.assertTrue(simple_tests, commands)
            self.assertTrue(any(c[-2:] == ["--parallel", "1"] for c in simple_tests), simple_tests)
            self.assertTrue(any(c[:2] == ["gzip", "-t"] for c in commands))
            self.assertTrue(any(c[:2] == ["bzip2", "-t"] for c in commands))
            self.assertTrue(any(c and c[0] == "file" for c in commands))
            linkage_tool = "otool" if sys.platform == "darwin" else "ldd"
            self.assertTrue(any(c and c[0] == linkage_tool for c in commands))
            for cmd in commands:
                if cmd and cmd[0] in ("otool", "ldd", "file"):
                    self.assertFalse(
                        any(arg.endswith("cpp-release/megahit") for arg in cmd), cmd
                    )
            self.assertTrue(any(c[-1:] == ["dumpversion"] for c in commands))

            for cmd in commands:
                self.assertNotIn("benchmark/prepare_tools.sh", cmd)
                self.assertFalse(any("linux_check.py" in part for part in cmd))
                self.assertFalse(any("linux_benchmark.py" in part for part in cmd))
                self.assertFalse(any("prepare_extended.py" in part for part in cmd))
                self.assertFalse("prepare" in cmd and "benchmark/benchmark.py" in cmd)
                for flag in ("-B", "--target-dir"):
                    if flag in cmd:
                        target = cmd[cmd.index(flag) + 1]
                        self.assertNotEqual(Path(target).name, "release", cmd)
                        self.assertIn("pre-push", target, cmd)

            oracle_preparation = next(
                index for index, command in enumerate(commands)
                if "benchmark/prepare_oracle.sh" in command
            )
            cargo_tests = next(
                index for index, command in enumerate(commands)
                if command[:2] == ["cargo", "test"]
            )
            self.assertLess(oracle_preparation, cargo_tests)
            summaries = list((root / "build/pre-push").glob("*/summary.json"))
            self.assertEqual(len(summaries), 1)
            summary = json.loads(summaries[0].read_text())
            self.assertEqual(summary["status"], "passed")
            self.assertEqual(summary["mode"], "default")

    def test_force_staged_oracle_source_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self._make_fixture(tmp)
            root = fixture[0]
            source = root / "benchmark/tools/megahit-cpp/src"
            source.mkdir(parents=True)
            payload = source / "main.cpp"
            payload.write_text("int main() { return 0; }\n")
            subprocess.run(
                ["git", "add", "-f", "benchmark/tools/megahit-cpp/src/main.cpp"],
                cwd=root,
                check=True,
            )
            completed = self._run_pre_push(fixture, ["--check-artifact-policy"])
            self.assertNotEqual(completed.returncode, 0)
            self.assertIn("benchmark/tools/megahit-cpp/src/main.cpp", completed.stderr)
            self.assertIn("never staged", completed.stderr)

    def test_cpp_oracle_source_override_is_honored(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self._make_fixture(tmp)
            source = Path(tmp) / "custom oracle"
            completed = self._run_pre_push(
                fixture, [], {"MEGAHIT_ORACLE_SOURCE_DIR": str(source)}
            )
            self.assertEqual(completed.returncode, 0, completed.stderr + completed.stdout)
            commands = self._logged_commands(fixture[2])
            configure = next(
                command for command in commands
                if command[:1] == ["cmake"] and "-S" in command
            )
            self.assertEqual(configure[configure.index("-S") + 1], str(source))

    def test_full_reaches_preparation_linux_and_extended_acceptance_uniquely(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self._make_fixture(tmp)
            run_sets = []
            for _ in range(2):
                fixture[2].write_text("") if fixture[2].exists() else None
                completed = self._run_pre_push(fixture, ["--full"])
                self.assertEqual(completed.returncode, 0, completed.stderr + completed.stdout)
                commands = self._logged_commands(fixture[2])
                self._assert_no_push_or_speed_test(commands, fixture[3])
                joined = [" ".join(c) for c in commands]

                def index_of(fragment):
                    matches = [i for i, s in enumerate(joined) if fragment in s]
                    self.assertTrue(matches, f"missing {fragment}: {joined}")
                    return matches[0]

                prep_orig = index_of("benchmark/benchmark.py prepare")
                prep_ext = index_of("benchmark/prepare_extended.py")
                tools = index_of("benchmark/prepare_tools.sh")
                linux = index_of("benchmark/linux_check.py")
                extended_idx = index_of("benchmark/linux_benchmark.py")
                self.assertLess(max(prep_orig, prep_ext), tools)
                self.assertLess(tools, linux)
                self.assertLess(linux, extended_idx)
                self.assertTrue(any("cargo" in c and "test" in c for c in commands))
                self.assertTrue(any("simple_test" in c for c in commands))

                ext_cmd = commands[extended_idx]
                run_set = ext_cmd[ext_cmd.index("--run-set") + 1]
                self.assertTrue(run_set.startswith("pre-push-"), run_set)
                run_sets.append(run_set)
            self.assertEqual(len(set(run_sets)), 2)

    def test_full_rejects_dirty_or_untracked_sources_before_expensive_steps(self):
        mutations = (
            ("tracked", "rust/src/lib.rs", False),
            ("staged", "rust/src/lib.rs", True),
            ("untracked", "rust/src/untracked_helper.rs", False),
            ("untracked_py", "benchmark/extra_input.py", False),
        )
        for kind, rel, staged in mutations:
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as tmp:
                fixture = self._make_fixture(tmp)
                root = fixture[0]
                (root / rel).write_text("dirty change\n")
                if staged:
                    subprocess.run(["git", "add", rel], cwd=root, check=True)
                completed = self._run_pre_push(fixture, ["--full"])
                self.assertNotEqual(completed.returncode, 0)
                commands = self._logged_commands(fixture[2])
                joined = " ".join(" ".join(c) for c in commands)
                self.assertNotIn("linux_benchmark.py", joined)
                self.assertNotIn("linux_check.py", joined)
                self.assertNotIn("docker", joined)

    def test_fail_fast_stops_after_failed_step_and_preserves_logs(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self._make_fixture(tmp)
            root = fixture[0]
            completed = self._run_pre_push(
                fixture, ["--full"], {"PRE_PUSH_FAKE_FAIL": "linux_check.py"}
            )
            self.assertNotEqual(completed.returncode, 0)
            commands = self._logged_commands(fixture[2])
            joined = [" ".join(c) for c in commands]
            self.assertTrue(any("linux_check.py" in s for s in joined), joined)
            self.assertFalse(any("linux_benchmark.py" in s for s in joined), joined)
            summaries = list((root / "build/pre-push").glob("*/summary.json"))
            self.assertEqual(len(summaries), 1)
            summary = json.loads(summaries[0].read_text())
            self.assertEqual(summary["status"], "failed")
            failed = [s for s in summary["steps"] if s["status"] == "failed"]
            self.assertEqual(len(failed), 1)
            log_file = Path(failed[0]["log"])
            self.assertTrue(log_file.is_file())
            self.assertIn("injected failure", log_file.read_text())
            self.assertTrue((summaries[0].parent).as_posix().endswith("pre-push/" + summaries[0].parent.name))
            status_out = subprocess.check_output(["git", "status", "--porcelain"], cwd=root, text=True)
            self.assertEqual(status_out, "", f"tracked/untracked pollution: {status_out}")


    @unittest.skipUnless(
        platform.system() == "Darwin" and platform.machine() == "arm64",
        "Apple Silicon host preflight behavior",
    )
    def test_apple_silicon_missing_homebrew_deps_fails_early_before_build_steps(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self._make_fixture(tmp)
            empty_prefix = Path(tmp) / "empty-homebrew"
            empty_prefix.mkdir()
            completed = self._run_pre_push(
                fixture, [], {"HOMEBREW_PREFIX": str(empty_prefix)}
            )
            self.assertNotEqual(completed.returncode, 0)
            combined = completed.stderr + completed.stdout
            self.assertIn("brew install llvm libomp", combined)
            self.assertIn("libomp", combined)
            self.assertIn(str(empty_prefix), combined)
            commands = self._logged_commands(fixture[2])
            self.assertFalse(any(cmd and cmd[0] == "cmake" for cmd in commands), commands)
            self.assertFalse(any(cmd and cmd[0] == "cargo" for cmd in commands), commands)
            summaries = list(
                (fixture[0] / "build/pre-push").glob("*/summary.json")
            )
            self.assertEqual(len(summaries), 1)
            self.assertEqual(json.loads(summaries[0].read_text())["status"], "failed")

    @unittest.skipUnless(
        platform.system() == "Darwin" and platform.machine() == "arm64",
        "Apple Silicon host preflight behavior",
    )
    def test_apple_silicon_custom_homebrew_prefix_is_honored(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self._make_fixture(tmp)
            prefix = Path(tmp) / "custom-brew"
            (prefix / "opt/llvm/bin").mkdir(parents=True)
            for compiler in ("clang", "clang++"):
                path = prefix / "opt/llvm/bin" / compiler
                path.write_text("#!/bin/sh\n")
                path.chmod(0o755)
            (prefix / "opt/libomp/lib").mkdir(parents=True)
            (prefix / "opt/libomp/lib/libomp.dylib").write_bytes(b"dylib")
            (prefix / "opt/libomp/include").mkdir(parents=True)
            completed = self._run_pre_push(
                fixture, [], {"HOMEBREW_PREFIX": str(prefix)}
            )
            self.assertEqual(completed.returncode, 0, completed.stderr + completed.stdout)
            commands = self._logged_commands(fixture[2])
            configure = [c for c in commands if c[:1] == ["cmake"] and "-S" in c][-1]
            self.assertIn(
                f"-DCMAKE_C_COMPILER={prefix}/opt/llvm/bin/clang", configure
            )
            self.assertIn(
                f"-DCMAKE_CXX_COMPILER={prefix}/opt/llvm/bin/clang++", configure
            )
            self.assertIn(
                f"-DCMAKE_CXX_FLAGS=-I{prefix}/opt/libomp/include -mcpu=native",
                configure,
            )


class PrePushDocumentationTests(unittest.TestCase):
    def test_preparation_and_apple_fallback_wording_matches_behavior(self):
        root = Path(__file__).resolve().parent.parent
        bench = (root / "benchmark/README.md").read_text()
        self.assertNotIn("repairs only derived decompressed references", bench)
        self.assertIn("deterministically rewrites the derived FASTQ", bench)
        self.assertIn("`extended_provenance.json`", bench)
        self.assertIn("brew install llvm libomp", bench)
        self.assertNotIn("on Linux or non-Homebrew hosts", bench)

    def test_pre_push_commands_scope_cleanliness_and_logs_documented(self):
        root = Path(__file__).resolve().parent.parent
        readmes = (root / "README.md").read_text(), (root / "benchmark/README.md").read_text()
        for text in readmes:
            self.assertIn("bash benchmark/pre_push.sh", text)
            self.assertIn("--full", text)
            self.assertIn("build/pre-push/", text)
        bench = readmes[1]
        self.assertIn("git diff --check", bench)
        self.assertIn("untracked", bench)
        self.assertIn("--check-artifact-policy", bench)
        self.assertNotIn("Benchmark results remain visible", bench)
        self.assertIn("ignored by Git", bench)
        for path in ("build/pre-push/anything/provenance.json", "benchmark/results/run/x"):
            subprocess.run(["git", "check-ignore", "-q", path], cwd=root, check=True)


class LinuxPerformanceDocumentationTests(unittest.TestCase):
    def test_root_readme_distinguishes_cpu_targeting_from_linux_scheduling(self):
        text = (lc.ROOT / "README.md").read_text()
        section = " ".join(text.split("### Linux performance diagnosis", 1)[1].split())
        for required in (
            "target-cpu=native",
            "generic ARM64",
            "30.27",
            "30.05",
            "53.23",
            "1.07",
            "1,134,342",
            "2,700,247",
            "results/linux-optimization-review-1/summary.json",
            "not a stable performance median",
            "unmet",
        ):
            self.assertIn(required, section, required)

    def test_rust_guide_records_linux_profile_and_benchmark_evidence(self):
        rust = (lc.ROOT / "RUST.md").read_text()
        section = rust.split("### Linux scheduling and CPU targeting", 1)[1]
        for required in (
            "generic ARM64",
            "53.23",
            "1.07",
            "1,134,342",
            "results/linux-perf-candidate-1/report-flat.txt",
            "not a stable median",
            "unmet",
        ):
            self.assertIn(required, section, required)
        benchmark = (lc.ROOT / "benchmark/README.md").read_text()
        section = " ".join(benchmark.split("## Linux performance investigation", 1)[1].split())
        for required in (
            "30.00",
            "17.89",
            "1.6769144773616544",
            "results/linux-optimization-review-1/summary.json",
            "results/linux-optimization-review-1/source.patch",
            "full candidate working-tree diff",
            "not an isolated I/O patch",
            "No candidate production, test, or benchmark-harness code changes",
            "68 intermediates",
            "not a stable median",
            "unmet",
        ):
            self.assertIn(required, section, required)
        self.assertIn("best 24-thread diagnostic", section)
        self.assertTrue(benchmark.endswith("\n"))

    def test_documented_native_acceptance_cli_matches_committed_interface(self):
        text = (lc.ROOT / "benchmark/README.md").read_text()
        section = text.split("## Native Rust acceptance", 1)[1].split("## Commands", 1)[0]
        cli = subprocess.check_output(
            ["git", "show", "HEAD:benchmark/rust_benchmark.py"],
            cwd=lc.ROOT,
            text=True,
        )
        if "--max-wall-ratio" in cli:
            self.assertIn("--max-wall-ratio", section)
        else:
            self.assertNotIn("--max-wall-ratio", section)


if __name__ == "__main__":
    unittest.main()
