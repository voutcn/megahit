import hashlib
import os
import subprocess
import tempfile
import unittest
from unittest import mock
from pathlib import Path

from benchmark import benchmark as bh
from benchmark.benchmark import ROOT
from benchmark import linux_check as lc


def oracle_fixture(tmp, origin=None):
    upstream = tmp / "upstream"
    upstream.mkdir()
    subprocess.run(["git", "init", "-q"], cwd=upstream, check=True)
    (upstream / "CMakeLists.txt").write_text("cmake_minimum_required(VERSION 3.10)\n")
    subprocess.run(["git", "add", "CMakeLists.txt"], cwd=upstream, check=True)
    subprocess.run(
        ["git", "-c", "user.name=Test", "-c", "user.email=test@example.com",
         "commit", "-qm", "fixture"],
        cwd=upstream,
        check=True,
    )
    commit = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=upstream, text=True
    ).strip()
    patch = tmp / "empty.patch"
    patch.write_bytes(b"")
    source = tmp / "megahit-cpp"
    environment = os.environ.copy()
    environment.update(
        {
            "MEGAHIT_ORACLE_URL": str(origin or upstream),
            "MEGAHIT_ORACLE_COMMIT": commit,
            "MEGAHIT_ORACLE_SOURCE_DIR": str(source),
            "MEGAHIT_ORACLE_BUILD_DIR": str(tmp / "release"),
            "MEGAHIT_ORACLE_PATCH": str(patch),
        }
    )
    return environment, upstream, source, commit, patch


def prepare_oracle(environment, cwd):
    return subprocess.run(
        ["bash", str(ROOT / "benchmark/prepare_oracle.sh"), "--source-only"],
        cwd=cwd,
        env=environment,
        capture_output=True,
        text=True,
    )


class OraclePreparationTests(unittest.TestCase):
    def test_pinned_source_download_is_idempotent_and_ignored(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            environment, _, source, commit, _ = oracle_fixture(tmp)
            first = prepare_oracle(environment, tmp)
            self.assertEqual(first.returncode, 0, first.stderr)
            second = prepare_oracle(environment, tmp)
            self.assertEqual(second.returncode, 0, second.stderr)
            actual = subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=source, text=True
            ).strip()
            self.assertEqual(actual, commit)
            self.assertEqual(
                (source / "CMakeLists.txt").read_text(),
                "cmake_minimum_required(VERSION 3.10)\n",
            )
            subprocess.run(["git", "check-ignore", "-q", "benchmark/tools/megahit-cpp"], cwd=ROOT, check=True)
            self.assertEqual(second.stdout, first.stdout)

    def test_interrupted_empty_checkout_recovers(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            environment, upstream, source, commit, _ = oracle_fixture(tmp)
            source.mkdir()
            subprocess.run(["git", "init", "-q"], cwd=source, check=True)
            subprocess.run(["git", "remote", "add", "origin", str(upstream)], cwd=source, check=True)
            completed = prepare_oracle(environment, tmp)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            actual = subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=source, text=True
            ).strip()
            self.assertEqual(actual, commit)

    def test_wrong_origin_is_rejected_without_replacing_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            environment, upstream, source, commit, _ = oracle_fixture(tmp)
            other = tmp / "other-repository"
            other.mkdir()
            environment["MEGAHIT_ORACLE_URL"] = str(other)
            source.mkdir()
            subprocess.run(["git", "init", "-q"], cwd=source, check=True)
            subprocess.run(["git", "remote", "add", "origin", str(upstream)], cwd=source, check=True)
            subprocess.run(["git", "fetch", "--depth", "1", "origin", commit], cwd=source, check=True, capture_output=True)
            subprocess.run(["git", "checkout", "--detach", "FETCH_HEAD"], cwd=source, check=True, capture_output=True)
            completed = prepare_oracle(environment, tmp)
            self.assertNotEqual(completed.returncode, 0)
            self.assertIn("origin URL", completed.stderr)
            self.assertIn("refusing to overwrite", completed.stderr)
            self.assertEqual(
                subprocess.check_output(["git", "remote", "get-url", "origin"], cwd=source, text=True).strip(),
                str(upstream),
            )

    def test_staged_and_untracked_oracle_changes_are_rejected(self):
        for kind in ("staged", "unstaged", "untracked"):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as tmp:
                tmp = Path(tmp)
                environment, _, source, _, _ = oracle_fixture(tmp)
                prepared = prepare_oracle(environment, tmp)
                self.assertEqual(prepared.returncode, 0, prepared.stderr)
                if kind == "untracked":
                    (source / "unexpected.cpp").write_text("// unexpected\n")
                else:
                    with (source / "CMakeLists.txt").open("a") as handle:
                        handle.write("# unexpected\n")
                    if kind == "staged":
                        subprocess.run(["git", "add", "CMakeLists.txt"], cwd=source, check=True)
                completed = prepare_oracle(environment, tmp)
                self.assertNotEqual(completed.returncode, 0)
                expected = "untracked files" if kind == "untracked" else "unexpected source changes"
                self.assertIn(expected, completed.stderr)

    def test_shared_provenance_checks_all_source_hashes(self):
        from benchmark import oracle as oracle_tools

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            environment, upstream, source, commit, patch = oracle_fixture(tmp)
            self.assertEqual(prepare_oracle(environment, tmp).returncode, 0)
            with mock.patch.dict(os.environ, environment):
                provenance = oracle_tools.oracle_provenance()
                self.assertEqual(provenance["commit"], commit)
                self.assertEqual(provenance["url"], str(upstream))
                self.assertEqual(provenance["source_dir"], str(source.resolve()))
                self.assertEqual(provenance["patch_sha256"], hashlib.sha256(b"").hexdigest())
                self.assertEqual(provenance["effective_diff_sha256"], hashlib.sha256(b"").hexdigest())
                self.assertEqual(patch.read_bytes(), b"")
                with (source / "CMakeLists.txt").open("a") as handle:
                    handle.write("# staged tampering\n")
                subprocess.run(["git", "add", "CMakeLists.txt"], cwd=source, check=True)
                with self.assertRaisesRegex(ValueError, "effective oracle patch"):
                    oracle_tools.oracle_provenance()
                subprocess.run(["git", "restore", "--staged", "--worktree", "CMakeLists.txt"], cwd=source, check=True)
                (source / "unexpected.cpp").write_text("// unexpected\n")
                with self.assertRaisesRegex(ValueError, "untracked"):
                    oracle_tools.oracle_provenance()

    def test_missing_source_has_preparation_guidance(self):
        with tempfile.TemporaryDirectory() as tmp:
            missing = Path(tmp) / "missing-oracle"
            with mock.patch.dict(os.environ, {"MEGAHIT_ORACLE_SOURCE_DIR": str(missing)}):
                with self.assertRaisesRegex(ValueError, "prepare_oracle.sh"):
                    lc.source_provenance()

    def test_cpp_build_provenance_requires_verified_oracle(self):
        with tempfile.TemporaryDirectory() as tmp:
            with mock.patch.object(bh, "RESULTS_DIR", Path(tmp)), \
                    mock.patch.object(bh, "oracle_provenance", create=True,
                                      side_effect=ValueError("unverified oracle")):
                with self.assertRaisesRegex(ValueError, "unverified oracle"):
                    bh.record_build_provenance("unverified-oracle")

    def test_oracle_source_and_patch_are_pinned_and_legacy_source_is_removed(self):
        self.assertFalse((ROOT / "src").exists())
        self.assertFalse((ROOT / "CMakeLists.txt").exists())
        self.assertFalse((ROOT / "Dockerfile").exists())
        self.assertFalse((ROOT / ".travis.yml").exists())
        self.assertFalse((ROOT / "azure-pipelines.yml").exists())
        self.assertFalse((ROOT / ".clang-format").exists())
        self.assertFalse((ROOT / "codecov.yml").exists())
        patch = (ROOT / "benchmark/oracle.patch").read_text()
        self.assertIn("num_threads(1)", patch)
        self.assertIn("#include <cstdlib>", patch)
        script = (ROOT / "benchmark/prepare_oracle.sh").read_text()
        self.assertIn("e2342251cadbe1f4a20b671a9794a6ec09931e4e", script)
        self.assertIn("https://github.com/voutcn/megahit.git", script)
        self.assertIn("--source-only", script)
        self.assertIn("refusing to overwrite", script)
        for path in ("benchmark/linux_check.py", "benchmark/linux_benchmark.py"):
            text = (ROOT / path).read_text()
            self.assertIn("cmake -S /oracle", text)
            self.assertIn("dst=/oracle,readonly", text)
        self.assertIn("benchmark/tools/", (ROOT / ".gitignore").read_text())
        self.assertIn("benchmark/tools", (ROOT / ".dockerignore").read_text())
        self.assertIn('cmake", "-S", str(ORACLE_SOURCE_DIR)', (ROOT / "benchmark/pre_push.sh").read_text())

    def test_documentation_describes_downloaded_oracle(self):
        for name in ("README.md", "RUST.md", "benchmark/README.md"):
            text = (ROOT / name).read_text()
            self.assertIn("benchmark/prepare_oracle.sh", text, name)
            self.assertIn("benchmark/tools/megahit-cpp", text, name)
        benchmark = (ROOT / "benchmark/README.md").read_text()
        self.assertNotIn("cmake -S . -B release", benchmark)
        self.assertIn("e2342251cadbe1f4a20b671a9794a6ec09931e4e", benchmark)

    def test_oracle_provenance_matches_effective_patch(self):
        provenance = lc.source_provenance()
        oracle = provenance["oracle"]
        self.assertEqual(
            oracle["commit"],
            "e2342251cadbe1f4a20b671a9794a6ec09931e4e",
        )
        self.assertEqual(oracle["url"], "https://github.com/voutcn/megahit.git")
        self.assertEqual(oracle["patch_sha256"], oracle["effective_diff_sha256"])

    def test_nonempty_unowned_build_directory_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            build = tmp / "release"
            build.mkdir()
            (build / "unexpected.txt").write_text("keep me")
            environment = os.environ.copy()
            environment["MEGAHIT_ORACLE_BUILD_DIR"] = str(build)
            completed = subprocess.run(
                ["bash", str(ROOT / "benchmark/prepare_oracle.sh"), "--source-only"],
                cwd=tmp,
                env=environment,
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(completed.returncode, 0)
            self.assertIn("refusing to overwrite", completed.stderr)
            self.assertEqual((build / "unexpected.txt").read_text(), "keep me")


if __name__ == "__main__":
    unittest.main()
