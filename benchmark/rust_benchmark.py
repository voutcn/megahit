#!/usr/bin/env python3

"""Build, run, and verify the native Rust rewrite against the accepted C++ baseline."""

import argparse
import collections
import filecmp
import hashlib
import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

if __package__:
    from .benchmark import (  # noqa: E402
        MANIFEST_PATH,
        PROVENANCE_PATH,
        RESULTS_DIR,
        SCRATCH_DIR,
        benchmark_environment,
        ensure_fresh_directory,
        ensure_quast,
        fasta_stats,
        file_record,
        final_run_dirs,
        load_manifest,
        parse_macos_time,
        prepared_read_paths,
        run_quast,
        sha256_file,
        validate_execution_provenance,
        write_json,
    )
else:
    from benchmark import (  # noqa: E402
        MANIFEST_PATH,
        PROVENANCE_PATH,
        RESULTS_DIR,
        SCRATCH_DIR,
        benchmark_environment,
        ensure_fresh_directory,
        ensure_quast,
        fasta_stats,
        file_record,
        final_run_dirs,
        load_manifest,
        parse_macos_time,
        prepared_read_paths,
        run_quast,
        sha256_file,
        validate_execution_provenance,
        write_json,
    )

RUST_DIR = ROOT / "rust"
RUST_BUILD_DIR = RUST_DIR / "target/release"
BASELINE_RUN_SET = "m3-native-e234225"
BASELINE_DIR = RESULTS_DIR / BASELINE_RUN_SET
REPETITIONS = 3
MEMORY_BYTES = 64 * 1024**3
RUSTFLAGS = "-C target-cpu=native"


def _run(command, **kwargs):
    return subprocess.run(command, cwd=ROOT, check=True, **kwargs)


def build_native(log_path=None):
    environment = os.environ.copy()
    environment["RUSTFLAGS"] = RUSTFLAGS
    command = [
        "cargo",
        "build",
        "--manifest-path",
        str(RUST_DIR / "Cargo.toml"),
        "--release",
        "--bins",
        "--locked",
    ]
    if log_path is None:
        _run(command, env=environment)
    else:
        with Path(log_path).open("wb") as log:
            _run(command, env=environment, stdout=log, stderr=subprocess.STDOUT)
    for binary in ("megahit", "megahit_core"):
        if not (RUST_BUILD_DIR / binary).is_file():
            raise ValueError(f"missing Rust binary: {RUST_BUILD_DIR / binary}")
    return command


def _command_output(command):
    return subprocess.check_output(command, cwd=ROOT, text=True).strip()


def record_build_provenance(run_root, build_command):
    source_diff = subprocess.check_output(
        ["git", "diff", "--binary", "HEAD", "--", "rust", "benchmark"],
        cwd=ROOT,
    )
    provenance = {
        "commands": {
            "build": build_command,
            "rustflags": RUSTFLAGS,
            "cargo_profile": {
                "opt-level": 3,
                "lto": "thin",
                "codegen-units": 1,
            },
            "cpp_baseline_flags": "-O3 -DNDEBUG -mcpu=apple-m3",
        },
        "git_commit": _command_output(["git", "rev-parse", "HEAD"]),
        "source_diff_sha256": hashlib.sha256(source_diff).hexdigest(),
        "rustc": _command_output(["rustc", "--version"]),
        "cargo": _command_output(["cargo", "--version"]),
        "python": sys.version,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpu": _command_output(["sysctl", "-n", "machdep.cpu.brand_string"]),
        "physical_cpus": int(_command_output(["sysctl", "-n", "hw.physicalcpu"])),
        "memory_bytes": int(_command_output(["sysctl", "-n", "hw.memsize"])),
        "binaries": {
            name: file_record(RUST_BUILD_DIR / name)
            for name in ("megahit", "megahit_core")
        },
        "harness": {
            name: file_record(path)
            for name, path in {
                "rust_benchmark.py": ROOT / "benchmark/rust_benchmark.py",
                "benchmark.py": ROOT / "benchmark/benchmark.py",
                "datasets.json": MANIFEST_PATH,
                "Cargo.toml": RUST_DIR / "Cargo.toml",
                "Cargo.lock": RUST_DIR / "Cargo.lock",
            }.items()
        },
        "baseline": {
            "run_set": BASELINE_RUN_SET,
            "summary": file_record(BASELINE_DIR / "summary.json"),
            "verification": file_record(BASELINE_DIR / "verification.json"),
        },
    }
    write_json(Path(run_root) / "build-provenance.json", provenance)
    return provenance


def validate_baseline_inputs(input_provenance, baseline):
    if baseline.get("run_set") != BASELINE_RUN_SET:
        raise ValueError("unexpected C++ baseline run set")
    if baseline["inputs"]["manifest_sha256"] != input_provenance["manifest_sha256"]:
        raise ValueError("Rust and C++ dataset manifests differ")
    for dataset_name, prepared in input_provenance["datasets"].items():
        accepted = baseline["inputs"]["datasets"][dataset_name]
        for mate in ("forward", "reverse"):
            if prepared["reads"][mate]["sha256"] != accepted["reads"][mate]["sha256"]:
                raise ValueError(f"Rust and C++ {dataset_name}/{mate} reads differ")
        for key in ("path", "decompressed"):
            prepared_reference = (
                prepared["reference"]
                if key == "path"
                else prepared["reference"]["decompressed"]
            )
            accepted_reference = (
                accepted["reference"]
                if key == "path"
                else accepted["reference"]["decompressed"]
            )
            if prepared_reference["sha256"] != accepted_reference["sha256"]:
                raise ValueError(f"Rust and C++ {dataset_name} references differ")


def run_single(run_root, dataset_name, dataset, label, threads, expected_hashes):
    run_dir = run_root / dataset_name / label
    ensure_fresh_directory(run_dir)
    scratch = SCRATCH_DIR / run_root.name / dataset_name / label
    ensure_fresh_directory(scratch)
    first_read, second_read = prepared_read_paths(dataset_name, dataset["accession"])
    output_dir = run_dir / "megahit_out"
    time_path = run_dir / "time.txt"
    command = [
        "/usr/bin/time",
        "-l",
        "-o",
        str(time_path),
        str(RUST_BUILD_DIR / "megahit"),
        "-1",
        str(first_read),
        "-2",
        str(second_read),
        "-o",
        str(output_dir),
        "--tmp-dir",
        str(scratch),
        "--min-count",
        "2",
        "--min-contig-len",
        "200",
        "--mem-flag",
        "2",
        "-m",
        str(MEMORY_BYTES),
        "--k-list",
        dataset["k_list"],
        "-t",
        str(threads),
    ]
    environment, recorded_environment = benchmark_environment(threads)
    write_json(
        run_dir / "command.json",
        {
            "command": command,
            "environment": recorded_environment,
            "cwd": str(ROOT),
            "dataset": dataset_name,
            "label": label,
            "threads": threads,
        },
    )
    started = time.monotonic()
    with (run_dir / "driver.log").open("wb") as log:
        completed = subprocess.run(
            command,
            cwd=ROOT,
            env=environment,
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    monotonic_wall = time.monotonic() - started
    if completed.returncode:
        raise RuntimeError(
            f"Rust MEGAHIT failed for {dataset_name}/{label}; see {run_dir / 'driver.log'}"
        )
    source_final = output_dir / "final.contigs.fa"
    if not source_final.is_file():
        raise ValueError(f"missing Rust output: {source_final}")
    final = run_dir / "final.contigs.fa"
    shutil.copyfile(source_final, final)
    metrics = {
        "dataset": dataset_name,
        "label": label,
        "threads": threads,
        **parse_macos_time(time_path.read_text()),
        "monotonic_wall_seconds": monotonic_wall,
        "final_sha256": sha256_file(final),
        "final_stats": fasta_stats(final),
        "run_directory": str(run_dir.relative_to(ROOT)),
    }
    write_json(run_dir / "metrics.json", metrics)
    print(
        f"{dataset_name}/{label}: {metrics['wall_seconds']:.2f}s, "
        f"RSS {metrics['max_rss_bytes'] / 2**30:.2f} GiB, "
        f"final {metrics['final_sha256']}",
        flush=True,
    )
    if metrics["final_sha256"] != expected_hashes["final_sha256"]:
        raise ValueError(
            f"Rust/C++ final FASTA mismatch for {dataset_name}/{label}: "
            f"{metrics['final_sha256']} != {expected_hashes['final_sha256']}"
        )
    run_quast(run_root, dataset_name, run_dir)
    metrics["quast_sha256"] = sha256_file(run_dir / "quast/report.tsv")
    if metrics["quast_sha256"] != expected_hashes["quast_sha256"]:
        raise ValueError(
            f"Rust/C++ QUAST mismatch for {dataset_name}/{label}: "
            f"{metrics['quast_sha256']} != {expected_hashes['quast_sha256']}"
        )
    write_json(run_dir / "metrics.json", metrics)
    return metrics


def fasta_multiset(path):
    records = collections.Counter()
    header = None
    sequence = []
    with Path(path).open("rb") as handle:
        for line in handle:
            line = line.rstrip(b"\r\n")
            if line.startswith(b">"):
                if header is not None:
                    records[(header, b"".join(sequence))] += 1
                header = line[1:]
                sequence = []
            elif line:
                if header is None:
                    raise ValueError(f"sequence before FASTA header: {path}")
                sequence.append(line)
    if header is not None:
        records[(header, b"".join(sequence))] += 1
    return records


def compare_intermediates(cpp_run, rust_run):
    cpp_root = cpp_run / "megahit_out/intermediate_contigs"
    rust_root = rust_run / "megahit_out/intermediate_contigs"
    if not cpp_root.is_dir() or not rust_root.is_dir():
        raise ValueError(f"missing intermediate directory: {cpp_root} or {rust_root}")
    cpp_files = {path.name: path for path in cpp_root.iterdir() if path.is_file()}
    rust_files = {path.name: path for path in rust_root.iterdir() if path.is_file()}
    if cpp_files.keys() != rust_files.keys():
        raise ValueError(
            f"intermediate file sets differ for {rust_run}: "
            f"only C++={sorted(cpp_files.keys() - rust_files.keys())}, "
            f"only Rust={sorted(rust_files.keys() - cpp_files.keys())}"
        )
    for name in sorted(cpp_files):
        cpp_path, rust_path = cpp_files[name], rust_files[name]
        if name.endswith((".local.fa", ".bubble_seq.fa")):
            if fasta_multiset(cpp_path) != fasta_multiset(rust_path):
                raise ValueError(f"decoded record multiset differs: {rust_path}")
        elif not filecmp.cmp(cpp_path, rust_path, shallow=False):
            raise ValueError(f"stable intermediate differs: {rust_path}")
    return len(cpp_files)


def distribution(values):
    return {
        "values": list(values),
        "min": min(values),
        "median": statistics.median(values),
        "max": max(values),
    }


def verify(run_set):
    run_root = RESULTS_DIR / run_set
    baseline = json.loads((BASELINE_DIR / "summary.json").read_text())
    manifest = load_manifest()
    input_provenance = json.loads(PROVENANCE_PATH.read_text())
    validate_execution_provenance(run_root, manifest, input_provenance, MANIFEST_PATH)
    validate_baseline_inputs(input_provenance, baseline)
    results = {"run_set": run_set, "baseline_run_set": BASELINE_RUN_SET, "datasets": {}, "passed": True}
    for dataset_name in manifest:
        runs = final_run_dirs(run_root, dataset_name)
        baseline_runs = final_run_dirs(BASELINE_DIR, dataset_name)
        if len(runs) != REPETITIONS or len(baseline_runs) != REPETITIONS:
            raise ValueError("exactly three Rust and C++ runs are required")
        metrics = [json.loads((run / "metrics.json").read_text()) for run in runs]
        cpp_metrics = [
            json.loads((run / "metrics.json").read_text()) for run in baseline_runs
        ]
        expected = baseline["datasets"][dataset_name]
        intermediate_counts = []
        for index, (run, cpp_run) in enumerate(zip(runs, baseline_runs), 1):
            final = run / "final.contigs.fa"
            cpp_final = cpp_run / "final.contigs.fa"
            quast = run / "quast/report.tsv"
            cpp_quast = cpp_run / "quast/report.tsv"
            for path in (final, quast):
                if not path.is_file():
                    raise ValueError(f"missing required output: {path}")
            if not filecmp.cmp(final, cpp_final, shallow=False):
                raise ValueError(f"Rust/C++ final FASTA bytes differ: {final}")
            if not filecmp.cmp(quast, cpp_quast, shallow=False):
                raise ValueError(f"Rust/C++ QUAST TSV bytes differ: {quast}")
            if sha256_file(final) != expected["final_sha256"]:
                raise ValueError(f"accepted final hash mismatch: {final}")
            if sha256_file(quast) != expected["quast_sha256"]:
                raise ValueError(f"accepted QUAST hash mismatch: {quast}")
            intermediate_counts.append(compare_intermediates(cpp_run, run))
            print(f"{dataset_name}/final-{index}: exact outputs and intermediates PASS", flush=True)

        rust_wall = distribution([metric["wall_seconds"] for metric in metrics])
        cpp_wall = distribution([metric["wall_seconds"] for metric in cpp_metrics])
        rust_rss = distribution([metric["max_rss_bytes"] for metric in metrics])
        cpp_rss = distribution([metric["max_rss_bytes"] for metric in cpp_metrics])
        ratio = rust_wall["median"] / cpp_wall["median"]
        passed = ratio <= 1.00
        results["passed"] &= passed
        results["datasets"][dataset_name] = {
            "accession": expected["accession"],
            "threads": expected["selected_threads"],
            "passed": passed,
            "final_sha256": expected["final_sha256"],
            "quast_sha256": expected["quast_sha256"],
            "cpp": {
                "wall_seconds": cpp_wall,
                "max_rss_bytes": cpp_rss,
                "runs": [str(run.relative_to(ROOT)) for run in baseline_runs],
            },
            "rust": {
                "wall_seconds": rust_wall,
                "max_rss_bytes": rust_rss,
                "runs": [str(run.relative_to(ROOT)) for run in runs],
                "metrics": metrics,
            },
            "median_wall_ratio": ratio,
            "median_rss_ratio": rust_rss["median"] / cpp_rss["median"],
            "intermediate_files_compared_per_run": intermediate_counts,
            "final_stats": fasta_stats(runs[0] / "final.contigs.fa"),
        }
        print(
            f"{dataset_name}: median wall Rust {rust_wall['median']:.2f}s / "
            f"C++ {cpp_wall['median']:.2f}s = {ratio:.6f} "
            f"{'PASS' if passed else 'FAIL'}",
            flush=True,
        )
    write_json(run_root / "verification.json", results)
    write_json(run_root / "summary.json", results)
    write_report(run_root, results)
    failures = [
        f"{name}={result['median_wall_ratio']:.6f}"
        for name, result in results["datasets"].items()
        if not result["passed"]
    ]
    if failures:
        raise ValueError(
            "median Rust/C++ wall ratios exceed 1.00: " + ", ".join(failures)
        )
    return results


def write_report(run_root, results):
    lines = [
        f"# Native Rust acceptance: `{results['run_set']}`",
        "",
        f"Accepted C++ baseline: `{BASELINE_RUN_SET}`. Three fresh Rust outputs and QUAST reports were compared byte-for-byte with the three accepted C++ runs. Stable retained intermediates matched byte-for-byte; `.local.fa` and `.bubble_seq.fa` matched as decoded record multisets.",
        "",
        "Rust release build: Cargo `opt-level=3`, thin LTO, one code-generation unit, `RUSTFLAGS=\"-C target-cpu=native\"`. Accepted C++ build: `-O3 -DNDEBUG -mcpu=apple-m3`.",
        "",
        "| Dataset | Threads | Final FASTA SHA256 | QUAST TSV SHA256 | Rust wall median (range), s | C++ wall median (range), s | Median ratio | Rust peak RSS median, GiB | C++ peak RSS median, GiB |",
        "|---|---:|---|---|---:|---:|---:|---:|---:|",
    ]
    for name, result in results["datasets"].items():
        rust = result["rust"]
        cpp = result["cpp"]
        lines.append(
            f"| {name} `{result['accession']}` | {result['threads']} | "
            f"`{result['final_sha256']}` | `{result['quast_sha256']}` | "
            f"{rust['wall_seconds']['median']:.2f} ({rust['wall_seconds']['min']:.2f}–{rust['wall_seconds']['max']:.2f}) | "
            f"{cpp['wall_seconds']['median']:.2f} ({cpp['wall_seconds']['min']:.2f}–{cpp['wall_seconds']['max']:.2f}) | "
            f"{result['median_wall_ratio']:.6f} | "
            f"{rust['max_rss_bytes']['median'] / 2**30:.2f} | "
            f"{cpp['max_rss_bytes']['median'] / 2**30:.2f} |"
        )
    lines.extend(
        [
            "",
            "All distributions contain three fresh runs. Wall time and peak RSS come from `/usr/bin/time -l`; QUAST 5.3.0 uses the same digest-pinned Docker image as the accepted baseline.",
            "",
        ]
    )
    (Path(run_root) / "REPORT.md").write_text("\n".join(lines))


def execute(run_set):
    if not PROVENANCE_PATH.is_file():
        raise ValueError("run the C++ benchmark prepare step before Rust acceptance")
    run_root = RESULTS_DIR / run_set
    ensure_fresh_directory(run_root)
    build_command = build_native(run_root / "rust-build.log")
    record_build_provenance(run_root, build_command)
    manifest = load_manifest()
    input_provenance = json.loads(PROVENANCE_PATH.read_text())
    validate_execution_provenance(run_root, manifest, input_provenance, MANIFEST_PATH)
    baseline = json.loads((BASELINE_DIR / "summary.json").read_text())
    validate_baseline_inputs(input_provenance, baseline)
    ensure_quast(run_root)
    for dataset_name, dataset in manifest.items():
        expected = baseline["datasets"][dataset_name]
        threads = expected["selected_threads"]
        for repetition in range(1, REPETITIONS + 1):
            run_single(
                run_root,
                dataset_name,
                dataset,
                f"final-{repetition}",
                threads,
                expected,
            )
    return verify(run_set)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser("build", help="build the optimized Rust driver and core")
    for command in ("execute", "verify"):
        subparser = subparsers.add_parser(command)
        subparser.add_argument("--run-set", required=True)
    args = parser.parse_args(argv)
    if args.command == "build":
        build_native()
        return
    if args.command == "execute":
        execute(args.run_set)
    else:
        verify(args.run_set)


if __name__ == "__main__":
    main()
