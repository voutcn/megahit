#!/usr/bin/env bash
set -euo pipefail

ROOT=$(CDPATH= cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
cd "$ROOT"

exec python3 - "$ROOT" "$@" <<'PY'
import argparse
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path, PurePosixPath

ROOT = Path(sys.argv[1]).resolve()
ORACLE_SOURCE_DIR = Path(os.environ.get(
    "MEGAHIT_ORACLE_SOURCE_DIR", ROOT / "benchmark/tools/megahit-cpp"
)).expanduser()
if not ORACLE_SOURCE_DIR.is_absolute():
    ORACLE_SOURCE_DIR = ROOT / ORACLE_SOURCE_DIR
CLI_ARGS = sys.argv[2:]

ARTIFACT_DIRS = {"data", "results", "scratch", "tools"}
VENDOR_DIRS = {
    "vendor", "vendors", "external", "externals",
    "third_party", "third-party", "thirdparty",
}
SEQUENCE_SUFFIXES = (".fastq", ".fq", ".fasta", ".fa", ".fna", ".ffn", ".faa")
COMPRESSION_SUFFIXES = (".gz", ".bz2", ".xz", ".zst")
ARCHIVE_SUFFIXES = (".tgz", ".tar", ".tar.gz", ".tar.bz2", ".tar.xz", ".tar.zst", ".zip", ".7z")
EXCLUDED_UNTRACKED_PREFIXES = (
    "benchmark/data/",
    "benchmark/results/",
    "benchmark/scratch/",
    "build/",
    "release/",
    "rust/target/",
)


def git_output(args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def staged_paths():
    raw = git_output([
        "diff", "--cached", "--no-renames", "--name-only", "-z",
        "--diff-filter=ACMR",
    ])
    return [os.fsdecode(item) for item in raw.split(b"\0") if item]


def head_tracked_paths():
    raw = git_output(["ls-tree", "-r", "-z", "--name-only", "HEAD"])
    return {os.fsdecode(item) for item in raw.split(b"\0") if item}


def is_payload_name(name):
    lower = name.lower()
    if lower.endswith(ARCHIVE_SUFFIXES):
        return True
    if lower.endswith(COMPRESSION_SUFFIXES):
        lower = lower.rsplit(".", 1)[0]
    return lower.endswith(SEQUENCE_SUFFIXES)


def is_vendor_dir(part):
    return part in VENDOR_DIRS or part.startswith((
        "vendor-", "vendor_", "external-", "external_",
    ))


def artifact_policy_violations(paths, tracked):
    violations = []
    for path in paths:
        rel = PurePosixPath(path)
        parts = rel.parts
        reasons = []
        if rel.is_absolute() or ".." in parts or not parts:
            reasons.append("unsafe repository-relative path")
        if len(parts) >= 2 and parts[0] == "benchmark" and parts[1] in ARTIFACT_DIRS:
            reasons.append("benchmark data/results/scratch/tools directory is ignored and never staged")
        if any(is_vendor_dir(part) for part in parts[:-1]) or (parts and is_vendor_dir(parts[-1])):
            reasons.append("benchmark vendor/external/third-party source directory is not allowed")
        if is_payload_name(path):
            if parts and parts[0] == "test_data":
                pass
            elif path in tracked:
                pass
            else:
                reasons.append("sequence/reference payload or archive must not be committed")
        if reasons:
            violations.append(f"{path}: {'; '.join(reasons)}")
    return violations


def check_artifact_policy():
    paths = staged_paths()
    violations = artifact_policy_violations(paths, head_tracked_paths())
    return paths, violations


def clean_acceptance_state():
    diff = subprocess.run(["git", "diff", "--quiet", "HEAD", "--"], cwd=ROOT)
    if diff.returncode not in (0, 1):
        raise RuntimeError(f"git diff exited with {diff.returncode}")
    raw = git_output(["ls-files", "--others", "--exclude-standard", "-z"])
    untracked_sources = []
    for item in raw.split(b"\0"):
        if not item:
            continue
        name = os.fsdecode(item)
        parts = name.split("/")
        if (
            name.endswith((".pyc", ".DS_Store", ".part"))
            or "__pycache__" in parts
            or "target" in parts[:-1]
            or name.startswith(EXCLUDED_UNTRACKED_PREFIXES)
            or not (ROOT / name).is_file()
        ):
            continue
        untracked_sources.append(name)
    problems = []
    if diff.returncode != 0:
        problems.append("tracked or staged changes are present relative to HEAD")
    if untracked_sources:
        problems.append(f"untracked source/build inputs present: {sorted(untracked_sources)}")
    if problems:
        raise RuntimeError("full acceptance requires a clean tree: " + "; ".join(problems))


def parse_args(argv):
    parser = argparse.ArgumentParser(
        description="Local repository pre-push verification (never pushes)."
    )
    parser.add_argument("--full", action="store_true", help="also run Docker Linux and extended five-way acceptance")
    parser.add_argument(
        "--check-artifact-policy",
        action="store_true",
        help="only check staged paths against the artifact policy and exit",
    )
    return parser.parse_args(argv)


def cpp_configure_command(build_dir):
    cmd = [
        "cmake", "-S", str(ORACLE_SOURCE_DIR), "-B", str(build_dir),
        "-DCMAKE_BUILD_TYPE=Release",
        "-DCMAKE_CXX_FLAGS_RELEASE=-O3 -DNDEBUG",
    ]
    if platform.system() == "Darwin" and platform.machine() == "arm64":
        prefix = Path(os.environ.get("HOMEBREW_PREFIX", "/opt/homebrew"))
        llvm_prefix = prefix / "opt/llvm"
        libomp_prefix = prefix / "opt/libomp"
        clang = llvm_prefix / "bin/clang"
        clangxx = llvm_prefix / "bin/clang++"
        libomp_lib = libomp_prefix / "lib/libomp.dylib"
        libomp_include = libomp_prefix / "include"
        missing = [
            str(path)
            for path, present in (
                (clang, clang.is_file()),
                (clangxx, clangxx.is_file()),
                (libomp_lib, libomp_lib.is_file()),
                (libomp_include, libomp_include.is_dir()),
            )
            if not present
        ]
        if missing:
            raise StepError(
                "Apple Silicon pre-push C++ build requires the tested Homebrew LLVM and "
                "libomp setup (missing: " + ", ".join(missing) + "). Install them with "
                "`brew install llvm libomp` or set HOMEBREW_PREFIX to an existing Homebrew "
                "installation; refusing an untested OpenMP-less fallback."
            )
        cmd.extend([
            f"-DCMAKE_C_COMPILER={clang}",
            f"-DCMAKE_CXX_COMPILER={clangxx}",
            f"-DCMAKE_CXX_FLAGS=-I{libomp_include} -mcpu=native",
            f"-DCMAKE_EXE_LINKER_FLAGS=-L{libomp_prefix}/lib -Wl,-rpath,{libomp_prefix}/lib",
            "-DOpenMP_CXX_FLAGS=-Xpreprocessor -fopenmp",
            "-DOpenMP_CXX_LIB_NAMES=omp",
            f"-DOpenMP_omp_LIBRARY={libomp_lib}",
        ])
        return cmd
    cmd.append("-DCMAKE_CXX_FLAGS=-march=native")
    return cmd


class StepError(RuntimeError):
    pass


def main():
    args = parse_args(CLI_ARGS)
    if args.check_artifact_policy:
        paths, violations = check_artifact_policy()
        if violations:
            print("Artifact policy failed; unstage or move these files:", file=sys.stderr)
            for violation in violations:
                print(f"  {violation}", file=sys.stderr)
            return 1
        print(f"Artifact policy passed ({len(paths)} staged paths checked).")
        return 0

    run_id = f"{time.time_ns()}-{os.getpid()}"
    run_root = ROOT / "build/pre-push" / run_id
    logs_dir = run_root / "logs"
    logs_dir.mkdir(parents=True, exist_ok=False)
    summary_path = run_root / "summary.json"
    commit = git_output(["rev-parse", "HEAD"]).decode().strip()
    summary = {
        "mode": "full" if args.full else "default",
        "git_commit": commit,
        "run_root": str(run_root),
        "status": "running",
        "steps": [],
        "artifact_policy": {},
        "pushed": False,
        "ignored_speed_test_run": False,
    }

    fake_runner = os.environ.get("MEGAHIT_PRE_PUSH_FAKE_RUNNER")

    def write_summary():
        summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")

    def run_step(name, cmd, env=None):
        log_path = logs_dir / f"{len(summary['steps']) + 1:02d}-{name}.log"
        entry = {
            "name": name,
            "command": [str(part) for part in cmd],
            "log": str(log_path),
            "status": "running",
        }
        summary["steps"].append(entry)
        write_summary()
        print(f"[pre-push] {name}: {entry['command']}", flush=True)
        child_env = os.environ.copy()
        if env:
            child_env.update(env)
        started = time.monotonic()
        try:
            if fake_runner:
                proc = subprocess.run(
                    [fake_runner, str(log_path), *[str(part) for part in cmd]],
                    cwd=ROOT, env=child_env, capture_output=True, text=True,
                )
                text = log_path.read_text(errors="replace") if log_path.exists() else ""
                if proc.stdout:
                    text += proc.stdout
                    with log_path.open("a", encoding="utf-8") as handle:
                        handle.write(proc.stdout)
                if proc.stderr:
                    with log_path.open("a", encoding="utf-8") as handle:
                        handle.write(proc.stderr)
                    text += proc.stderr
                returncode = proc.returncode
            else:
                with log_path.open("w") as handle:
                    proc = subprocess.run(
                        [str(part) for part in cmd],
                        cwd=ROOT, env=child_env,
                        stdout=handle, stderr=subprocess.STDOUT,
                    )
                returncode = proc.returncode
        except OSError as error:
            log_path.write_text(f"failed to start command: {error}\n")
            returncode = 127
        entry["returncode"] = returncode
        entry["seconds"] = round(time.monotonic() - started, 3)
        entry["status"] = "passed" if returncode == 0 else "failed"
        write_summary()
        if returncode != 0:
            tail = log_path.read_text(errors="replace")[-3000:] if log_path.exists() else ""
            raise StepError(f"{name} failed (exit {returncode}); see {log_path}\n{tail}")
        return log_path

    native_env = {
        "LC_ALL": "C",
        "TZ": "UTC",
        "RUSTFLAGS": "-C target-cpu=native",
        "CARGO_PROFILE_RELEASE_LTO": "thin",
        "CARGO_PROFILE_RELEASE_CODEGEN_UNITS": "1",
    }

    try:
        run_step("diff-check-worktree", ["git", "diff", "--check"])
        run_step("diff-check-staged", ["git", "diff", "--cached", "--check"])

        _, violations = check_artifact_policy()
        policy_log = logs_dir / "artifact-policy.log"
        if violations:
            policy_log.write_text("\n".join(violations) + "\n")
            summary["artifact_policy"] = {"passed": False, "violations": violations, "log": str(policy_log)}
            write_summary()
            raise StepError("artifact policy failed:\n" + "\n".join(violations))
        policy_log.write_text("artifact policy passed\n")
        summary["artifact_policy"] = {"passed": True, "log": str(policy_log)}

        cpp_dir = run_root / "cpp-release"
        cpp_configure = cpp_configure_command(cpp_dir)
        run_step("prepare-oracle", ["bash", "benchmark/prepare_oracle.sh"])

        if args.full:
            clean_acceptance_state()
            run_step("prepare-original-datasets", [sys.executable, "benchmark/benchmark.py", "prepare"])
            run_step("prepare-extended-datasets", [sys.executable, "benchmark/prepare_extended.py"])
            run_step("prepare-tools", ["bash", "benchmark/prepare_tools.sh"])

        run_step(
            "cargo-fmt", ["cargo", "fmt", "--manifest-path", "rust/Cargo.toml", "--", "--check"]
        )
        rust_target = run_root / "rust-target"
        run_step(
            "cargo-test-locked",
            ["cargo", "test", "--manifest-path", "rust/Cargo.toml", "--locked",
             "--target-dir", str(rust_target)],
        )
        run_step(
            "python-tests",
            [sys.executable, "-m", "unittest", "discover", "-s", "benchmark",
             "-t", ".", "-p", "test_*.py", "-v"],
        )

        test_data_link = run_root / "test_data"
        os.symlink(ROOT / "test_data", test_data_link)
        run_step("cmake-configure-native", cpp_configure)
        flags_file = cpp_dir / "CMakeFiles/megahit_core.dir/flags.make"
        if not flags_file.is_file():
            raise StepError(f"missing CMake flags file: {flags_file}")
        flags_text = flags_file.read_text()
        if not any(token in flags_text for token in ("-mcpu=native", "-march=native")):
            raise StepError(f"host-native CPU flag missing from {flags_file}")

        jobs = str(os.cpu_count() or 4)
        run_step("cmake-build-release", ["cmake", "--build", str(cpp_dir), "--parallel", jobs])
        run_step(
            "cpp-simple-test",
            ["cmake", "--build", str(cpp_dir), "--target", "simple_test", "--parallel", "1"],
        )
        run_step("gzip-bundled-input-check", ["gzip", "-t", str(ROOT / "test_data/r1.il.fa.gz")])
        run_step("bzip2-bundled-input-check", ["bzip2", "-t", str(ROOT / "test_data/r2.il.fa.bz2")])

        run_step(
            "cargo-build-native-release",
            ["cargo", "build", "--manifest-path", "rust/Cargo.toml", "--release", "--bins",
             "--locked", "--target-dir", str(rust_target)],
            env=native_env,
        )

        rust_bins = [rust_target / "release/megahit", rust_target / "release/megahit_core"]
        cpp_core_bins = [
            cpp_dir / "megahit_core",
            cpp_dir / "megahit_core_popcnt",
            cpp_dir / "megahit_core_no_hw_accel",
        ]
        cpp_driver = cpp_dir / "megahit"
        native_bins = rust_bins + cpp_core_bins
        for binary in [*native_bins, cpp_driver]:
            if not binary.is_file() or binary.stat().st_size == 0:
                raise StepError(f"missing or empty built binary: {binary}")

        file_log = run_step("binary-file-report", ["file", *native_bins])
        file_lines = file_log.read_text(errors="replace").splitlines()
        expected_token = "Mach-O" if platform.system() == "Darwin" else "ELF"
        for binary in native_bins:
            matches = [line for line in file_lines if str(binary) in line]
            if not matches or any(expected_token not in line for line in matches):
                raise StepError(f"file report lacks {expected_token} for {binary}: {matches}")

        link_cmd = (
            ["otool", "-L", *[str(b) for b in native_bins]]
            if platform.system() == "Darwin"
            else ["ldd", *[str(b) for b in native_bins]]
        )
        link_log = run_step("binary-linkage-check", link_cmd)
        link_text = link_log.read_text(errors="replace")
        if (
            not link_text.strip()
            or "not found" in link_text
            or "is not an object file" in link_text
        ):
            raise StepError(f"linkage check failed or empty:\n{link_text}")

        run_step("rust-core-dumpversion", [str(rust_bins[1]), "dumpversion"])
        run_step("cpp-core-dumpversion", [str(cpp_dir / "megahit_core"), "dumpversion"])

        if args.full:
            clean_acceptance_state()
            run_step(
                "linux-check",
                [sys.executable, "benchmark/linux_check.py", "--platform", "linux/arm64"],
            )
            clean_acceptance_state()
            run_set = f"pre-push-{commit[:12]}-{time.time_ns()}"
            summary["run_set"] = run_set
            write_summary()
            run_step(
                "extended-acceptance",
                [sys.executable, "benchmark/linux_benchmark.py", "--run-set", run_set,
                 "--platform", "linux/arm64"],
            )

        summary["status"] = "passed"
        write_summary()
        print(f"[pre-push] PASSED ({summary['mode']}); logs and provenance: {run_root}")
        return 0
    except Exception as error:
        summary["status"] = "failed"
        summary["error"] = str(error)
        write_summary()
        print(f"[pre-push] FAILED: {error}", file=sys.stderr)
        print(f"[pre-push] preserved logs and provenance: {run_root}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
PY
