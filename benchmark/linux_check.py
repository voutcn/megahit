#!/usr/bin/env python3

"""Build and test native Rust and C++ MEGAHIT in pinned Linux Docker."""

import argparse
import hashlib
import json
import subprocess
import time
from pathlib import Path

if __package__:
    from .benchmark import (
        ROOT,
        ensure_fresh_directory,
        file_record,
        sha256_file,
        write_json,
    )
    from .oracle import oracle_provenance, oracle_source_dir, prepare_oracle_source
    from .rust_benchmark import compare_intermediates
else:
    from benchmark import ROOT, ensure_fresh_directory, file_record, sha256_file, write_json
    from oracle import oracle_provenance, oracle_source_dir, prepare_oracle_source
    from rust_benchmark import compare_intermediates

PINNED_IMAGE = "rust:1.100.1-bookworm@sha256:ee8a3230f0354f37138a93947f3e75893448215e160623e125340aa2da114b1d"
IMAGE_TAG = "megahit-linux:task2"
DEFAULT_PLATFORM = "linux/arm64"
PLATFORMS = ("linux/arm64", "linux/amd64")
SOURCE_FILES = (
    ".dockerignore",
    "benchmark/Dockerfile.linux",
    "benchmark/oracle.patch",
    "benchmark/oracle.py",
    "benchmark/prepare_oracle.sh",
    "benchmark/test_oracle.py",
    "benchmark/prepare_tools.sh",
    "benchmark/linux_check.py",
    "benchmark/linux_benchmark.py",
    "benchmark/prepare_extended.py",
    "benchmark/test_extended.py",
    "benchmark/test_linux.py",
    "benchmark/test_build.py",
    "benchmark/benchmark.py",
    "benchmark/extended_datasets.json",
)
EXCLUDED_UNTRACKED_PREFIXES = (
    "benchmark/data/",
    "benchmark/results/",
    "benchmark/scratch/",
    "build/",
    "release/",
    "rust/target/",
)


def _command_output(command):
    return subprocess.check_output(command, cwd=ROOT, text=True).strip()


def image_tag(platform=DEFAULT_PLATFORM):
    if platform not in PLATFORMS:
        raise ValueError(f"unsupported Linux platform: {platform}")
    return f"{IMAGE_TAG}-{platform.split('/', 1)[1]}"


def verify_linux_platform_artifacts(platform, image_platform, binary_report, machine):
    if platform not in PLATFORMS:
        raise ValueError(f"unsupported Linux platform: {platform}")
    if image_platform != platform:
        raise ValueError(
            f"image platform {image_platform} does not match requested {platform}"
        )
    expected_machine, elf_token = {
        "linux/arm64": ("aarch64", "ARM aarch64"),
        "linux/amd64": ("x86_64", "x86-64"),
    }[platform]
    if machine != expected_machine:
        raise ValueError(
            f"ELF machine {machine} does not match {platform} ({expected_machine})"
        )
    lines = [line for line in binary_report.splitlines() if line.strip()]
    if not lines or "Mach-O" in binary_report:
        raise ValueError("Linux binary report is not a non-empty ELF report")
    for line in lines:
        if "ELF" not in line or elf_token not in line:
            raise ValueError(f"binary is not {platform} ELF output: {line}")


def source_provenance():
    source_diff = subprocess.check_output(
        ["git", "diff", "--binary", "HEAD"], cwd=ROOT
    )
    tracked_tree_clean = (
        subprocess.run(
            ["git", "diff", "--quiet", "HEAD", "--"], cwd=ROOT
        ).returncode
        == 0
    )
    raw_untracked = subprocess.check_output(
        ["git", "ls-files", "--others", "--exclude-standard", "-z"], cwd=ROOT
    ).decode("utf-8").split("\0")
    untracked_sources = sorted(
        {
            name
            for name in raw_untracked
            if name
            and not name.endswith((".pyc", ".DS_Store", ".part"))
            and "__pycache__" not in name.split("/")
            and "target" not in name.split("/")[:-1]
            and not name.startswith(EXCLUDED_UNTRACKED_PREFIXES)
            and (ROOT / name).is_file()
        }
    )
    return {
        "git_commit": _command_output(["git", "rev-parse", "HEAD"]),
        "source_diff_sha256": hashlib.sha256(source_diff).hexdigest(),
        "tracked_tree_clean": tracked_tree_clean,
        "untracked_sources": untracked_sources,
        "untracked_source_records": {
            name: file_record(ROOT / name) for name in untracked_sources
        },
        "source_files": {
            name: file_record(ROOT / name)
            for name in SOURCE_FILES
            if (ROOT / name).is_file()
        },
        "oracle": oracle_provenance(),
    }


def linux_environment():
    return {
        "LC_ALL": "C",
        "TZ": "UTC",
        "PYTHONHASHSEED": "0",
        "MEGAHIT_NUM_MERCY_FACTOR": "1.0",
        "OMP_DYNAMIC": "FALSE",
        "RUSTFLAGS": "-C target-cpu=native",
        "CARGO_PROFILE_RELEASE_LTO": "thin",
        "CARGO_PROFILE_RELEASE_CODEGEN_UNITS": "1",
        "MEGAHIT_PLATFORM": DEFAULT_PLATFORM,
    }


def docker_build_command(platform=DEFAULT_PLATFORM):
    if platform not in PLATFORMS:
        raise ValueError(f"unsupported Linux platform: {platform}")
    return [
        "docker",
        "build",
        f"--platform={platform}",
        "--tag",
        image_tag(platform),
        "--file",
        "benchmark/Dockerfile.linux",
        ".",
    ]


def docker_run_command(output_dir, platform=DEFAULT_PLATFORM, script="true"):
    if platform not in PLATFORMS:
        raise ValueError(f"unsupported Linux platform: {platform}")
    output_dir = Path(output_dir).resolve()
    command = [
        "docker",
        "run",
        "--rm",
        f"--platform={platform}",
        "--mount",
        f"type=bind,src={ROOT},dst=/src,readonly",
        "--mount",
        f"type=bind,src={output_dir},dst=/out",
        "--mount",
        f"type=bind,src={oracle_source_dir()},dst=/oracle,readonly",
        "--mount",
        f"type=bind,src={output_dir / 'cpp-release'},dst=/src/release,readonly",
    ]
    environment = linux_environment()
    environment["MEGAHIT_PLATFORM"] = platform
    for key, value in sorted(environment.items()):
        command.extend(["--env", f"{key}={value}"])
    command.extend([image_tag(platform), "bash", "-c", script])
    return command


def build_script():
    return r'''set -euo pipefail

cargo clean -p megahit --release --manifest-path /src/rust/Cargo.toml --target-dir /out/rust-target
mkdir -p /out/rust-target /out/cpp-release

cmake -S /oracle -B /out/cpp-release \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=gcc \
  -DCMAKE_CXX_COMPILER=g++ \
  -DCMAKE_CXX_FLAGS= \
  '-DCMAKE_CXX_FLAGS_RELEASE=-O3 -DNDEBUG'
cmake --build /out/cpp-release --parallel "$(nproc)"
cargo test --manifest-path /src/rust/Cargo.toml --locked --target-dir /out/rust-target
cargo build --manifest-path /src/rust/Cargo.toml --release --bins --locked --target-dir /out/rust-target

ln -sfn /src/test_data /out/test_data
cmake --build /out/cpp-release --target simple_test --parallel 1

/out/rust-target/release/megahit --test --keep-tmp-files -t 4 -o /out/rust-test-1/megahit_out
/out/rust-target/release/megahit --test --keep-tmp-files -t 4 -o /out/rust-test-2/megahit_out
cmp /out/rust-test-1/megahit_out/final.contigs.fa /out/rust-test-2/megahit_out/final.contigs.fa

gzip -t /src/test_data/r1.il.fa.gz
bzip2 -t /src/test_data/r2.il.fa.bz2
case "$MEGAHIT_PLATFORM" in
  linux/arm64) test "$(uname -m)" = aarch64 ;;
  linux/amd64) test "$(uname -m)" = x86_64 ;;
  *) exit 2 ;;
esac
file /out/rust-target/release/megahit /out/rust-target/release/megahit_core \
  /out/cpp-release/megahit_core > /out/binary-file.txt
ldd /out/rust-target/release/megahit > /out/linkage.txt
ldd /out/rust-target/release/megahit_core >> /out/linkage.txt
ldd /out/cpp-release/megahit_core >> /out/linkage.txt

python3 - <<'PY'
import json
import platform
import subprocess

packages = ["cmake", "g++", "make", "python3", "zlib1g-dev", "libbz2-dev", "gzip", "bzip2", "file", "time"]
def output(command):
    return subprocess.check_output(command, text=True, stderr=subprocess.STDOUT).strip()
report = {
    "platform": platform.platform(),
    "machine": platform.machine(),
    "python": platform.python_version(),
    "cargo": output(["cargo", "--version"]),
    "rustc": output(["rustc", "--version"]),
    "cmake": output(["cmake", "--version"]).splitlines()[0],
    "gcc": output(["gcc", "--version"]).splitlines()[0],
    "g++": output(["g++", "--version"]).splitlines()[0],
    "gzip": output(["gzip", "--version"]).splitlines()[0],
    "bzip2": output(["bzip2", "--help"]).splitlines()[0],
    "packages": {
        package: output(["dpkg-query", "-W", "-f=${Version}", package])
        for package in packages
    },
}
with open("/out/tool-versions.json", "w") as handle:
    json.dump(report, handle, indent=2, sort_keys=True)
    handle.write("\n")
PY
'''


def run_checked(command, log_path):
    with Path(log_path).open("wb") as log:
        subprocess.run(command, cwd=ROOT, check=True, stdout=log, stderr=subprocess.STDOUT)


def run_linux_checks(platform=DEFAULT_PLATFORM, output_dir=None):
    if platform not in PLATFORMS:
        raise ValueError(f"unsupported Linux platform: {platform}")
    oracle_before = prepare_oracle_source()
    if output_dir is None:
        output_dir = ROOT / "build/linux" / f"{platform.replace('/', '-')}-{time.time_ns()}"
    output_dir = Path(output_dir).resolve()
    ensure_fresh_directory(output_dir)
    (output_dir / "cpp-release").mkdir()
    image_build = docker_build_command(platform)
    run_checked(image_build, output_dir / "image-build.log")
    docker_run = docker_run_command(output_dir, platform, build_script())
    run_checked(docker_run, output_dir / "docker-check.log")
    if oracle_provenance() != oracle_before:
        raise ValueError("C++ oracle changed during Linux build and checks")

    first = output_dir / "rust-test-1"
    second = output_dir / "rust-test-2"
    compared = compare_intermediates(first, second)
    if compared == 0:
        raise ValueError("bundled Rust runs retained no intermediate files")
    binary_report = (output_dir / "binary-file.txt").read_text()
    if "Mach-O" in binary_report or binary_report.count("ELF") < 3:
        raise ValueError("Linux binaries are not all fresh ELF outputs")
    image_platform = _command_output([
        "docker", "image", "inspect", image_tag(platform), "--format", "{{.Os}}/{{.Architecture}}"
    ])
    tool_versions = json.loads((output_dir / "tool-versions.json").read_text())
    verify_linux_platform_artifacts(
        platform, image_platform, binary_report, tool_versions["machine"]
    )
    linkage = (output_dir / "linkage.txt").read_text()
    provenance = {
        **source_provenance(),
        "platform": platform,
        "image": image_tag(platform),
        "pinned_image": PINNED_IMAGE,
        "resolved_image": json.loads(
            _command_output([
                "docker", "image", "inspect", image_tag(platform), "--format", "{{json .RepoDigests}}"
            ])
        ),
        "image_platform": image_platform,
        "commands": {
            "image_build": image_build,
            "docker_run": docker_run,
            "intermediate_policy": "stable bytes; local/bubble decoded record multisets",
            "intermediate_files_compared": compared,
        },
        "binaries": {
            name: file_record(output_dir / path)
            for name, path in {
                "rust_megahit": "rust-target/release/megahit",
                "rust_megahit_core": "rust-target/release/megahit_core",
                "cpp_megahit_core": "cpp-release/megahit_core",
            }.items()
        },
        "tool_versions": tool_versions,
        "binary_file_report": binary_report,
        "linkage": linkage,
        "host_binary_reused": False,
    }
    write_json(output_dir / "linux-provenance.json", provenance)
    return provenance


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--platform", choices=PLATFORMS, default=DEFAULT_PLATFORM)
    parser.add_argument("--output-dir")
    parser.add_argument(
        "--datasets",
        action="store_true",
        help=(
            "prepare/validate extended inputs for the separate extended acceptance "
            "(python3 benchmark/linux_benchmark.py --run-set NAME); "
            "does not itself run extended acceptance"
        ),
    )
    return parser


def parse_args(argv=None):
    return build_parser().parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.datasets:
        if __package__:
            from .prepare_extended import prepare_extended
        else:
            from prepare_extended import prepare_extended
        prepare_extended()
        print(
            "Prepared extended inputs; run extended acceptance separately with "
            "python3 benchmark/linux_benchmark.py --run-set NAME",
            flush=True,
        )
    provenance = run_linux_checks(args.platform, args.output_dir)
    print(
        f"Linux {provenance['platform']} checks passed; "
        f"image {provenance['image_platform']}"
    )


if __name__ == "__main__":
    main()
