#!/usr/bin/env python3

"""Extended Linux/macOS C++/Rust byte-identity acceptance for GAGE-B datasets."""

import argparse
import filecmp
import json
import os
import platform as host_platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path, PurePosixPath

if __package__:
    from . import benchmark as bh
    from . import linux_check as lc
    from .benchmark import (
        QUAST_IMAGE,
        RESULTS_DIR,
        ROOT,
        benchmark_environment,
        ensure_fresh_directory,
        ensure_quast,
        fasta_stats,
        file_record,
        parse_macos_time,
        prepared_read_paths,
        read_quast_report,
        run_quast,
        sha256_file,
        write_json,
    )
    from .prepare_extended import (
        EXTENDED_MANIFEST_PATH,
        EXTENDED_PROVENANCE_PATH,
        prepare_extended,
    )
    from .rust_benchmark import compare_intermediates
else:
    import benchmark as bh
    import linux_check as lc
    from benchmark import (
        QUAST_IMAGE,
        RESULTS_DIR,
        ROOT,
        benchmark_environment,
        ensure_fresh_directory,
        ensure_quast,
        fasta_stats,
        file_record,
        parse_macos_time,
        prepared_read_paths,
        read_quast_report,
        run_quast,
        sha256_file,
        write_json,
    )
    from prepare_extended import (
        EXTENDED_MANIFEST_PATH,
        EXTENDED_PROVENANCE_PATH,
        prepare_extended,
    )
    from rust_benchmark import compare_intermediates

THREADS = 24
MEMORY_BYTES = 64 * 1024**3
REQUIRED_RUN_LABELS = (
    "linux-cpp",
    "linux-rust-1",
    "linux-rust-2",
    "macos-rust-1",
    "macos-rust-2",
)


def ensure_fresh_output_directory(path):
    ensure_fresh_directory(path)
    return Path(path)


def _elapsed_seconds(value):
    parts = value.split(":")
    try:
        if len(parts) == 2:
            return int(parts[0]) * 60 + float(parts[1])
        if len(parts) == 3:
            return int(parts[0]) * 3600 + int(parts[1]) * 60 + float(parts[2])
    except ValueError as error:
        raise ValueError(f"invalid Linux elapsed time: {value}") from error
    raise ValueError(f"invalid Linux elapsed time: {value}")


def parse_linux_time(text):
    user = re.search(r"User time \(seconds\):\s*([0-9.]+)", text)
    system = re.search(r"System time \(seconds\):\s*([0-9.]+)", text)
    elapsed = re.search(
        r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*(\S+)", text
    )
    rss = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", text)
    exit_status = re.search(r"Exit status:\s*(-?\d+)", text)
    if not user or not system:
        raise ValueError("missing Linux user/system time")
    if not elapsed:
        raise ValueError("missing Linux elapsed wall time")
    if not rss:
        raise ValueError("missing Linux maximum resident set size")
    if not exit_status:
        raise ValueError("missing Linux exit status")
    return {
        "wall_seconds": _elapsed_seconds(elapsed.group(1)),
        "user_seconds": float(user.group(1)),
        "system_seconds": float(system.group(1)),
        "max_rss_bytes": int(rss.group(1)) * 1024,
        "exit_status": int(exit_status.group(1)),
    }


def host_to_container_path(path, run_root):
    resolved = Path(path).resolve()
    run_root_resolved = Path(run_root).resolve()
    root_resolved = ROOT.resolve()
    for base, prefix in ((run_root_resolved, PurePosixPath("/out")), (root_resolved, PurePosixPath("/src"))):
        try:
            relative = resolved.relative_to(base)
        except ValueError:
            continue
        return str(prefix / PurePosixPath(relative.as_posix()))
    raise ValueError(f"host path is outside run_root and repository root: {path}")


def container_to_host_path(path, run_root):
    pure = PurePosixPath(str(path))
    if not pure.is_absolute() or ".." in pure.parts or not pure.parts:
        raise ValueError(f"invalid container path: {path}")
    if pure.parts[1] == "out":
        return Path(run_root).resolve() / Path(*pure.parts[2:])
    if pure.parts[1] == "src":
        return ROOT.resolve() / Path(*pure.parts[2:])
    raise ValueError(f"unmapped container path: {path}")


def assembly_arguments(
    first_read, second_read, output_dir, scratch_dir, k_list, threads=THREADS
):
    return [
        "-1", str(first_read),
        "-2", str(second_read),
        "-o", str(output_dir),
        "--tmp-dir", str(scratch_dir),
        "--min-count", "2",
        "--min-contig-len", "200",
        "--mem-flag", "2",
        "-m", str(MEMORY_BYTES),
        "--k-list", str(k_list),
        "-t", str(threads),
    ]


def _docker_environment(platform):
    environment = lc.linux_environment()
    environment["MEGAHIT_PLATFORM"] = platform
    environment["OMP_NUM_THREADS"] = str(THREADS)
    return environment


def docker_benchmark_command(run_root, platform, inner_command, image=None):
    if platform not in lc.PLATFORMS:
        raise ValueError(f"unsupported Linux platform: {platform}")
    run_root = Path(run_root).resolve()
    run_root.mkdir(parents=True, exist_ok=True)
    command = [
        "docker",
        "run",
        "--rm",
        f"--platform={platform}",
        "--workdir",
        "/out",
        "--mount",
        f"type=bind,src={ROOT.resolve()},dst=/src,readonly",
        "--mount",
        f"type=bind,src={lc.oracle_source_dir()},dst=/oracle,readonly",
        "--mount",
        f"type=bind,src={run_root},dst=/out",
    ]
    for key, value in sorted(_docker_environment(platform).items()):
        command.extend(["--env", f"{key}={value}"])
    command.append(image or lc.image_tag(platform))
    command.extend(str(part) for part in inner_command)
    if any("docker.sock" in part for part in command):
        raise ValueError("refusing to mount the Docker socket into an assembly container")
    return command


def compare_acceptance_runs(runs):
    if set(runs) != set(REQUIRED_RUN_LABELS):
        raise ValueError(
            f"acceptance requires exactly these runs: {REQUIRED_RUN_LABELS}; got {sorted(runs)}"
        )
    ordered = [Path(runs[label]) for label in REQUIRED_RUN_LABELS]
    for label, run_dir in zip(REQUIRED_RUN_LABELS, ordered):
        final = run_dir / "final.contigs.fa"
        quast = run_dir / "quast/report.tsv"
        if not final.is_file() or final.stat().st_size == 0:
            raise ValueError(f"missing or empty final.contigs.fa for {label}: {final}")
        stats = fasta_stats(final)
        if stats["sequences"] == 0 or stats["bases"] == 0:
            raise ValueError(f"final.contigs.fa has no contigs for {label}: {final}")
        if not quast.is_file() or quast.stat().st_size == 0:
            raise ValueError(f"missing or empty quast/report.tsv for {label}: {quast}")
        read_quast_report(quast)

    reference_final = ordered[0] / "final.contigs.fa"
    reference_quast = ordered[0] / "quast/report.tsv"
    final_hashes = []
    quast_hashes = []
    for label, run_dir in zip(REQUIRED_RUN_LABELS, ordered):
        final = run_dir / "final.contigs.fa"
        quast = run_dir / "quast/report.tsv"
        if not filecmp.cmp(reference_final, final, shallow=False):
            raise ValueError(f"final.contigs.fa bytes differ for {label}: {final}")
        if not filecmp.cmp(reference_quast, quast, shallow=False):
            raise ValueError(f"quast/report.tsv bytes differ for {label}: {quast}")
        final_hashes.append(sha256_file(final))
        quast_hashes.append(sha256_file(quast))
    if len(set(final_hashes)) != 1 or len(set(quast_hashes)) != 1:
        raise ValueError("final or QUAST SHA256 hashes are not identical across five runs")

    intermediate_pairs = (
        ("linux-cpp", "linux-rust-1"),
        ("linux-cpp", "linux-rust-2"),
        ("linux-rust-1", "linux-rust-2"),
        ("macos-rust-1", "macos-rust-2"),
    )
    intermediate_counts = {}
    for left, right in intermediate_pairs:
        compared = compare_intermediates(Path(runs[left]), Path(runs[right]))
        if compared == 0:
            raise ValueError(f"no intermediate files compared for {left} vs {right}")
        intermediate_counts[f"{left} vs {right}"] = compared

    return {
        "passed": True,
        "final_sha256": final_hashes[0],
        "quast_sha256": quast_hashes[0],
        "final_stats": fasta_stats(reference_final),
        "quality": read_quast_report(reference_quast),
        "intermediate_files_compared": intermediate_counts,
        "runs": {
            label: {
                "path": str(Path(runs[label]).resolve()),
                "final_sha256": sha256_file(Path(runs[label]) / "final.contigs.fa"),
                "quast_sha256": sha256_file(Path(runs[label]) / "quast/report.tsv"),
            }
            for label in REQUIRED_RUN_LABELS
        },
    }


def _linux_build_script():
    return r'''set -euo pipefail
mkdir -p /out/linux-build/cpp-release
cmake -S /oracle -B /out/linux-build/cpp-release \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=gcc \
  -DCMAKE_CXX_COMPILER=g++ \
  -DCMAKE_CXX_FLAGS= \
  '-DCMAKE_CXX_FLAGS_RELEASE=-O3 -DNDEBUG'
cmake --build /out/linux-build/cpp-release --parallel "$(nproc)"
cargo build --manifest-path /src/rust/Cargo.toml --release --bins --locked \
  --target-dir /out/linux-build/rust-target

file /out/linux-build/rust-target/release/megahit \
  /out/linux-build/rust-target/release/megahit_core \
  /out/linux-build/cpp-release/megahit_core \
  /out/linux-build/cpp-release/megahit_core_popcnt \
  /out/linux-build/cpp-release/megahit_core_no_hw_accel \
  > /out/linux-build/binary-file.txt
ldd /out/linux-build/rust-target/release/megahit > /out/linux-build/linkage.txt
ldd /out/linux-build/rust-target/release/megahit_core >> /out/linux-build/linkage.txt
ldd /out/linux-build/cpp-release/megahit_core >> /out/linux-build/linkage.txt
uname -m > /out/linux-build/machine.txt

python3 - <<'PY'
import json
import platform
import subprocess

packages = [
    "cmake", "g++", "make", "python3", "zlib1g-dev", "libbz2-dev",
    "gzip", "bzip2", "file", "time",
]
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
    "packages": {
        package: output(["dpkg-query", "-W", "-f=${Version}", package])
        for package in packages
    },
}
with open("/out/linux-build/tool-versions.json", "w") as handle:
    json.dump(report, handle, indent=2, sort_keys=True)
    handle.write("\n")
PY
'''


def _command_output(command):
    return subprocess.check_output(command, cwd=ROOT, text=True).strip()


def build_linux_binaries(run_root, platform):
    run_root = Path(run_root).resolve()
    build_logs = ensure_fresh_output_directory(run_root / "linux-build-logs")
    image_build = lc.docker_build_command(platform)
    lc.run_checked(image_build, build_logs / "image-build.log")
    tag = lc.image_tag(platform)
    image_platform = _command_output([
        "docker", "image", "inspect", tag, "--format", "{{.Os}}/{{.Architecture}}"
    ])
    image_id = _command_output([
        "docker", "image", "inspect", tag, "--format", "{{.Id}}"
    ])
    repo_digests = json.loads(_command_output([
        "docker", "image", "inspect", tag, "--format", "{{json .RepoDigests}}"
    ]))
    build_command = docker_benchmark_command(
        run_root, platform, ["bash", "-c", _linux_build_script()], image=tag
    )
    lc.run_checked(build_command, build_logs / "linux-build.log")

    build_root = run_root / "linux-build"
    binary_report = (build_root / "binary-file.txt").read_text()
    tool_versions = json.loads((build_root / "tool-versions.json").read_text())
    machine = (build_root / "machine.txt").read_text().strip()
    lc.verify_linux_platform_artifacts(
        platform, image_platform, binary_report, tool_versions["machine"]
    )
    if machine != tool_versions["machine"]:
        raise ValueError("container uname machine differs from platform.machine()")

    binary_paths = {
        "rust_megahit": "linux-build/rust-target/release/megahit",
        "rust_megahit_core": "linux-build/rust-target/release/megahit_core",
        "cpp_driver": "linux-build/cpp-release/megahit",
        "cpp_megahit_core": "linux-build/cpp-release/megahit_core",
        "cpp_megahit_core_popcnt": "linux-build/cpp-release/megahit_core_popcnt",
        "cpp_megahit_core_no_hw_accel": "linux-build/cpp-release/megahit_core_no_hw_accel",
    }
    return {
        "platform": platform,
        "image": tag,
        "image_id": image_id,
        "image_repo_digests": repo_digests,
        "image_platform": image_platform,
        "pinned_base_image": lc.PINNED_IMAGE,
        "commands": {
            "image_build": image_build,
            "build_container": build_command,
        },
        "binary_file_report": binary_report,
        "linkage": (build_root / "linkage.txt").read_text(),
        "tool_versions": tool_versions,
        "binaries": {
            name: file_record(run_root / relative)
            for name, relative in binary_paths.items()
        },
        "fresh_cargo_target": True,
        "fresh_cmake_build_dir": True,
    }


def build_macos_rust(run_root):
    run_root = Path(run_root).resolve()
    target_dir = run_root / "macos-rust-target"
    binary_dir = target_dir / "release"
    command = [
        "cargo", "build",
        "--manifest-path", str(ROOT / "rust/Cargo.toml"),
        "--release", "--bins", "--locked",
        "--target-dir", str(target_dir),
    ]
    environment = os.environ.copy()
    fixed = {
        "RUSTFLAGS": "-C target-cpu=native",
        "CARGO_PROFILE_RELEASE_LTO": "thin",
        "CARGO_PROFILE_RELEASE_CODEGEN_UNITS": "1",
        "LC_ALL": "C",
        "TZ": "UTC",
    }
    environment.update(fixed)
    log_path = run_root / "macos-rust-build.log"
    started = time.monotonic()
    with log_path.open("wb") as log:
        subprocess.run(command, cwd=ROOT, env=environment, check=True, stdout=log, stderr=subprocess.STDOUT)
    elapsed = time.monotonic() - started
    binary_file = subprocess.check_output(
        ["file", str(binary_dir / "megahit"), str(binary_dir / "megahit_core")],
        text=True,
    )
    if "Mach-O" not in binary_file or "ELF" in binary_file:
        raise ValueError(f"macOS Rust build did not produce Mach-O binaries: {binary_file}")
    return {
        "command": command,
        "environment": fixed,
        "elapsed_seconds": elapsed,
        "log": file_record(log_path),
        "rustc": _command_output(["rustc", "--version"]),
        "cargo": _command_output(["cargo", "--version"]),
        "host_platform": host_platform.platform(),
        "host_machine": host_platform.machine(),
        "binary_file_report": binary_file,
        "binaries": {
            name: file_record(binary_dir / name) for name in ("megahit", "megahit_core")
        },
        "binary_dir": binary_dir,
        "fresh_cargo_target": True,
    }


def _record_and_copy_final(run_dir, metrics):
    source_final = run_dir / "megahit_out/final.contigs.fa"
    final = run_dir / "final.contigs.fa"
    if final.exists():
        raise ValueError(f"refusing to overwrite existing final output: {final}")
    if not source_final.is_file() or source_final.stat().st_size == 0:
        raise ValueError(f"missing or empty assembly output: {source_final}")
    stats = fasta_stats(source_final)
    if stats["sequences"] == 0 or stats["bases"] == 0:
        raise ValueError(f"assembly produced no non-empty contigs: {source_final}")
    shutil.copyfile(source_final, final)
    metrics.update(
        {
            "final_sha256": sha256_file(final),
            "final_stats": stats,
        }
    )
    write_json(run_dir / "metrics.json", metrics)
    return metrics


def run_linux_assembly(run_root, dataset_name, dataset, label, kind, platform):
    run_root = Path(run_root).resolve()
    run_dir = run_root / dataset_name / label
    ensure_fresh_output_directory(run_dir)
    scratch = ensure_fresh_output_directory(run_dir / "scratch")
    megahit_out = run_dir / "megahit_out"
    if megahit_out.exists():
        raise ValueError(f"refusing existing megahit_out: {megahit_out}")
    first_read, second_read = prepared_read_paths(
        dataset_name, dataset["accession"], provenance_path=EXTENDED_PROVENANCE_PATH
    )
    container_run_dir = host_to_container_path(run_dir, run_root)
    executable = (
        "/out/linux-build/cpp-release/megahit"
        if kind == "cpp"
        else "/out/linux-build/rust-target/release/megahit"
    )
    inner_arguments = assembly_arguments(
        host_to_container_path(first_read, run_root),
        host_to_container_path(second_read, run_root),
        f"{container_run_dir}/megahit_out",
        f"{container_run_dir}/scratch",
        dataset["k_list"],
        THREADS,
    )
    inner_command = ["/usr/bin/time", "-v", "-o", f"{container_run_dir}/time.txt", executable] + inner_arguments
    host_command = docker_benchmark_command(
        run_root, platform, inner_command, image=lc.image_tag(platform)
    )
    command_record = {
        "host_docker_command": host_command,
        "inner_command": inner_command,
        "platform": platform,
        "kind": kind,
        "dataset": dataset_name,
        "label": label,
        "threads": THREADS,
        "environment": _docker_environment(platform),
    }
    write_json(run_dir / "command.json", command_record)
    started = time.monotonic()
    with (run_dir / "driver.log").open("wb") as log:
        completed = subprocess.run(host_command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    monotonic_wall = time.monotonic() - started
    if completed.returncode:
        raise RuntimeError(
            f"Linux {kind} assembly failed for {dataset_name}/{label} "
            f"(exit {completed.returncode}); see {run_dir / 'driver.log'}"
        )
    time_text = (run_dir / "time.txt").read_text()
    timing = parse_linux_time(time_text)
    if timing["exit_status"] != 0:
        raise RuntimeError(f"Linux assembly exit status {timing['exit_status']} for {label}")
    metrics = {
        "dataset": dataset_name,
        "label": label,
        "kind": kind,
        "platform": platform,
        "threads": THREADS,
        **timing,
        "monotonic_wall_seconds": monotonic_wall,
    }
    return _record_and_copy_final(run_dir, metrics)


def run_macos_rust_assembly(run_root, dataset_name, dataset, label, binary_dir):
    run_root = Path(run_root).resolve()
    binary_dir = Path(binary_dir).resolve()
    run_dir = run_root / dataset_name / label
    ensure_fresh_output_directory(run_dir)
    scratch = ensure_fresh_output_directory(run_dir / "scratch")
    output_dir = run_dir / "megahit_out"
    first_read, second_read = prepared_read_paths(
        dataset_name, dataset["accession"], provenance_path=EXTENDED_PROVENANCE_PATH
    )
    time_path = run_dir / "time.txt"
    command = [
        "/usr/bin/time",
        "-l",
        "-o",
        str(time_path),
        str(binary_dir / "megahit"),
        *assembly_arguments(
            first_read, second_read, output_dir, scratch, dataset["k_list"], THREADS
        ),
    ]
    environment, recorded_environment = benchmark_environment(THREADS)
    write_json(
        run_dir / "command.json",
        {
            "command": command,
            "environment": recorded_environment,
            "cwd": str(ROOT),
            "dataset": dataset_name,
            "label": label,
            "kind": "rust",
            "platform": "macOS",
            "threads": THREADS,
        },
    )
    started = time.monotonic()
    with (run_dir / "driver.log").open("wb") as log:
        completed = subprocess.run(
            command, cwd=ROOT, env=environment, stdout=log, stderr=subprocess.STDOUT
        )
    monotonic_wall = time.monotonic() - started
    if completed.returncode:
        raise RuntimeError(
            f"macOS Rust assembly failed for {dataset_name}/{label}; see {run_dir / 'driver.log'}"
        )
    metrics = {
        "dataset": dataset_name,
        "label": label,
        "kind": "rust",
        "platform": f"macOS/{host_platform.machine()}",
        "threads": THREADS,
        **parse_macos_time(time_path.read_text()),
        "monotonic_wall_seconds": monotonic_wall,
    }
    return _record_and_copy_final(run_dir, metrics)


def _settings_summary(manifest):
    return {
        "threads": THREADS,
        "memory_bytes": MEMORY_BYTES,
        "memory_gib": 64,
        "mem_flag": 2,
        "min_count": 2,
        "min_contig_len": 200,
        "k_lists": {name: entry["k_list"] for name, entry in manifest.items()},
    }


def write_report(run_root, summary):
    run_root = Path(run_root)
    settings = summary["settings"]
    lines = [
        f"# Extended Linux/macOS acceptance: `{summary['run_set']}`",
        "",
        f"Result: **PASS** (correctness gate only; no speed gate or 2x performance claim).",
        "",
        f"- Tested Linux platform: `{summary['platform']}` (container machine `{summary['linux_build']['tool_versions']['machine']}`).",
        f"- Linux image: `{summary['linux_build']['image']}` (ID `{summary['linux_build']['image_id']}`, platform `{summary['linux_build']['image_platform']}`).",
        f"- Pinned base image: `{summary['linux_build']['pinned_base_image']}`.",
        f"- QUAST image: `{QUAST_IMAGE}` (host-side Docker execution; no Docker socket mounted into assembly containers).",
        f"- Source commit: `{summary['source_provenance']['git_commit']}` (tracked tree clean: `{summary['source_provenance']['tracked_tree_clean']}`, source diff SHA256 `{summary['source_provenance']['source_diff_sha256']}`).",
        f"- Settings: {settings['threads']} threads, {settings['memory_gib']} GiB (`{settings['memory_bytes']}` bytes) memory cap, `--mem-flag 2`, `--min-count 2`, `--min-contig-len 200`, manifest k-list per dataset.",
        "- Final `final.contigs.fa` and `quast/report.tsv` are byte-for-byte identical across all five runs per dataset. Stable intermediates compared bytewise; `.local.fa` and `.bubble_seq.fa` compared as complete decoded record multisets.",
        "",
        "## Acceptance hashes and assembly statistics",
        "",
        "| Dataset | k-list | Final FASTA SHA256 | QUAST TSV SHA256 | Contigs | Total bp | N50 | Genome fraction (%) | # contigs (QUAST) |",
        "|---|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for name, data in summary["datasets"].items():
        quality = data["quality"]
        stats = data["final_stats"]
        lines.append(
            f"| {name} | {data['k_list']} | `{data['final_sha256']}` | `{data['quast_sha256']}` | "
            f"{stats['sequences']} | {stats['bases']} | {stats['n50']} | "
            f"{quality.get('Genome fraction (%)', 'NA')} | {quality.get('# contigs', 'NA')} |"
        )
    lines.extend(
        [
            "",
            "## Per-run wall time, peak RSS, and hashes",
            "",
            "| Dataset | Run | Platform / kind | Wall (s) | User (s) | Sys (s) | Peak RSS (GiB) | Final SHA256 | QUAST SHA256 |",
            "|---|---|---|---:|---:|---:|---:|---|---|",
        ]
    )
    for name, data in summary["datasets"].items():
        for label in REQUIRED_RUN_LABELS:
            metric = data["run_metrics"][label]
            runs_entry = data["comparison"]["runs"][label]
            lines.append(
                f"| {name} | {label} | {metric['platform']} / {metric['kind']} | "
                f"{metric['wall_seconds']:.2f} | {metric['user_seconds']:.2f} | {metric['system_seconds']:.2f} | "
                f"{metric['max_rss_bytes'] / 2**30:.2f} | `{runs_entry['final_sha256']}` | `{runs_entry['quast_sha256']}` |"
            )
    lines.extend(["", "## Intermediate comparisons", ""])
    for name, data in summary["datasets"].items():
        counts = ", ".join(
            f"{pair}: {count} files"
            for pair, count in data["comparison"]["intermediate_files_compared"].items()
        )
        lines.append(f"- `{name}`: {counts}.")
    lines.extend(
        [
            "",
            "Machine-readable details are in `summary.json` and `verification.json`. Per-run commands (`command.json`), timing files (`time.txt`), `driver.log`, `metrics.json`, and `quast/report.tsv` are under `<dataset>/<label>/`. Linux build provenance is in `linux-build-provenance.json` and macOS Rust build provenance is in `macos-rust-build-provenance.json` (also embedded in `summary.json`).",
            "",
        ]
    )
    (run_root / "REPORT.md").write_text("\n".join(lines))


def verify_initial_source_provenance(source_prov):
    if not source_prov.get("oracle"):
        raise ValueError(
            "missing verified C++ oracle provenance; run `bash benchmark/prepare_oracle.sh --source-only`"
        )
    if not source_prov.get("tracked_tree_clean"):
        raise ValueError("tracked source tree is not clean; commit source before acceptance")
    if source_prov.get("untracked_sources"):
        raise ValueError(
            "untracked source/build inputs present before acceptance; commit or remove them: "
            f"{source_prov['untracked_sources']}"
        )


def verify_unchanged_source_provenance(before, after):
    verify_initial_source_provenance(after)
    if after.get("git_commit") != before.get("git_commit"):
        raise ValueError("git HEAD commit changed during Linux build")
    if after.get("source_diff_sha256") != before.get("source_diff_sha256"):
        raise ValueError("tracked source changed during Linux build")
    if after.get("untracked_source_records") != before.get("untracked_source_records"):
        raise ValueError("untracked source records changed during Linux build")
    if after.get("oracle") != before.get("oracle"):
        raise ValueError("C++ oracle changed during Linux build")


def execute(run_set, platform=lc.DEFAULT_PLATFORM):
    if platform not in lc.PLATFORMS:
        raise ValueError(f"unsupported Linux platform: {platform}")
    run_root = RESULTS_DIR / run_set
    ensure_fresh_output_directory(run_root)

    lc.prepare_oracle_source()
    source_prov = lc.source_provenance()
    verify_initial_source_provenance(source_prov)

    prepare_extended()
    manifest = json.loads(EXTENDED_MANIFEST_PATH.read_text())
    input_provenance = json.loads(EXTENDED_PROVENANCE_PATH.read_text())
    if sha256_file(EXTENDED_MANIFEST_PATH) != input_provenance["manifest_sha256"]:
        raise ValueError("extended manifest hash differs from extended provenance")
    if set(manifest) != set(input_provenance["datasets"]):
        raise ValueError("prepared extended dataset set differs from manifest")
    for name in manifest:
        prepared = input_provenance["datasets"][name]
        bh._verify_file_record(prepared["reads"]["forward"])
        bh._verify_file_record(prepared["reads"]["reverse"])
        bh._verify_file_record(prepared["reference"])
        bh._verify_file_record(prepared["reference"]["decompressed"])

    ensure_quast(run_root)
    print(f"[{run_set}] building fresh Linux C++ and Rust binaries ({platform})", flush=True)
    linux_build = build_linux_binaries(run_root, platform)
    write_json(run_root / "linux-build-provenance.json", linux_build)
    source_after_linux = lc.source_provenance()
    verify_unchanged_source_provenance(source_prov, source_after_linux)

    print(f"[{run_set}] building fresh macOS optimized Rust binaries", flush=True)
    macos_build = build_macos_rust(run_root)
    write_json(run_root / "macos-rust-build-provenance.json", {k: v for k, v in macos_build.items() if k != "binary_dir"})

    summary = {
        "run_set": run_set,
        "passed": False,
        "speed_gate_applied": False,
        "platform": platform,
        "settings": _settings_summary(manifest),
        "source_provenance": source_prov,
        "input_provenance_path": str(EXTENDED_PROVENANCE_PATH),
        "extended_provenance": input_provenance,
        "quast_image": QUAST_IMAGE,
        "linux_build": linux_build,
        "macos_rust_build": {k: v for k, v in macos_build.items() if k != "binary_dir"},
        "datasets": {},
    }

    for dataset_name, dataset in manifest.items():
        print(f"[{run_set}] dataset {dataset_name}: running five assemblies and QUAST", flush=True)
        metrics = {}
        metrics["linux-cpp"] = run_linux_assembly(
            run_root, dataset_name, dataset, "linux-cpp", "cpp", platform
        )
        for label in ("linux-rust-1", "linux-rust-2"):
            metrics[label] = run_linux_assembly(
                run_root, dataset_name, dataset, label, "rust", platform
            )
        for label in ("macos-rust-1", "macos-rust-2"):
            metrics[label] = run_macos_rust_assembly(
                run_root, dataset_name, dataset, label, macos_build["binary_dir"]
            )
        runs = {label: run_root / dataset_name / label for label in REQUIRED_RUN_LABELS}
        for run_dir in runs.values():
            run_quast(
                run_root, dataset_name, run_dir, provenance_path=EXTENDED_PROVENANCE_PATH
            )
            report_path = run_dir / "quast/report.tsv"
            if not report_path.is_file() or report_path.stat().st_size == 0:
                raise ValueError(f"missing or empty QUAST report: {report_path}")
        for label in REQUIRED_RUN_LABELS:
            metrics[label]["quast_sha256"] = sha256_file(runs[label] / "quast/report.tsv")
            write_json(runs[label] / "metrics.json", metrics[label])

        comparison = compare_acceptance_runs(runs)
        dataset_summary = {
            "accession": dataset["accession"],
            "k_list": dataset["k_list"],
            "passed": True,
            "final_sha256": comparison["final_sha256"],
            "quast_sha256": comparison["quast_sha256"],
            "final_stats": comparison["final_stats"],
            "quality": comparison["quality"],
            "comparison": comparison,
            "run_metrics": metrics,
            "wall_seconds_by_label": {
                label: metrics[label]["wall_seconds"] for label in REQUIRED_RUN_LABELS
            },
        }
        summary["datasets"][dataset_name] = dataset_summary
        write_json(run_root / "summary.json", summary)

    summary["passed"] = True
    write_json(run_root / "summary.json", summary)
    verification = {
        "run_set": run_set,
        "passed": True,
        "speed_gate_applied": False,
        "platform": platform,
        "datasets": {
            name: {
                "passed": entry["passed"],
                "final_sha256": entry["final_sha256"],
                "quast_sha256": entry["quast_sha256"],
                "intermediate_files_compared": entry["comparison"]["intermediate_files_compared"],
                "runs": entry["comparison"]["runs"],
            }
            for name, entry in summary["datasets"].items()
        },
    }
    write_json(run_root / "verification.json", verification)
    write_report(run_root, summary)
    print(f"[{run_set}] PASS; report: {run_root / 'REPORT.md'}", flush=True)
    return summary


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-set", required=True)
    parser.add_argument("--platform", choices=lc.PLATFORMS, default=lc.DEFAULT_PLATFORM)
    return parser


def parse_args(argv=None):
    return build_parser().parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    try:
        execute(args.run_set, args.platform)
    except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
        print(f"linux_benchmark: error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
