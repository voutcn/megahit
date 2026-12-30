#!/usr/bin/env python3

import argparse
import bz2
import concurrent.futures
import csv
import gzip
import hashlib
import itertools
import json
import os
import platform
import re
import shutil
import statistics
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.request
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parent.parent
BENCHMARK_DIR = ROOT / "benchmark"
DATA_DIR = BENCHMARK_DIR / "data"
RESULTS_DIR = BENCHMARK_DIR / "results"
SCRATCH_DIR = BENCHMARK_DIR / "scratch"
BUILD_DIR = ROOT / "release"
MANIFEST_PATH = BENCHMARK_DIR / "datasets.json"
PROVENANCE_PATH = DATA_DIR / "provenance.json"
THREAD_COUNTS = (8, 16, 24, 32)
QUAST_IMAGE = (
    "quay.io/biocontainers/quast@sha256:"
    "a8d5771c90e4fb6daf32885c56ccece7523344c4e7cd02aa1601a75dff885c22"
)


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    os.replace(temporary, path)


def _hash_file(path, algorithm):
    digest = hashlib.new(algorithm)
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_file(path):
    return _hash_file(path, "sha256")


def md5_file(path):
    return _hash_file(path, "md5")


def file_record(path):
    path = Path(path).resolve()
    try:
        display_path = str(path.relative_to(ROOT))
    except ValueError:
        display_path = str(path)
    return {
        "path": display_path,
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
    }


def _record_path(record):
    path = Path(record["path"])
    return path if path.is_absolute() else ROOT / path


def _verify_file_record(record):
    path = _record_path(record)
    if not path.is_file():
        raise ValueError(f"provenance file missing: {path}")
    if path.stat().st_size != record["bytes"]:
        raise ValueError(f"provenance byte count mismatch: {path}")
    if sha256_file(path) != record["sha256"]:
        raise ValueError(f"provenance SHA256 mismatch: {path}")
    return path


def validate_execution_provenance(run_root, manifest, input_provenance, manifest_path):
    if sha256_file(manifest_path) != input_provenance["manifest_sha256"]:
        raise ValueError("dataset manifest differs from prepared provenance")
    if set(manifest) != set(input_provenance["datasets"]):
        raise ValueError("prepared dataset set differs from manifest")
    for dataset_name in manifest:
        prepared = input_provenance["datasets"][dataset_name]
        _verify_file_record(prepared["reads"]["forward"])
        _verify_file_record(prepared["reads"]["reverse"])
        _verify_file_record(prepared["reference"])
        _verify_file_record(prepared["reference"]["decompressed"])
    build = json.loads((Path(run_root) / "build-provenance.json").read_text())
    for group in ("binaries", "harness"):
        if not build.get(group):
            raise ValueError(f"build provenance has no {group}")
        for record in build[group].values():
            _verify_file_record(record)


def prepared_read_paths(dataset_name, accession, provenance_path=None):
    path = PROVENANCE_PATH if provenance_path is None else Path(provenance_path)
    provenance = json.loads(path.read_text())
    reads = provenance["datasets"][dataset_name]["reads"]
    return (
        _record_path(reads["forward"]),
        _record_path(reads["reverse"]),
    )


def ensure_fresh_directory(path):
    path = Path(path)
    if path.exists():
        if not path.is_dir() or any(path.iterdir()):
            raise ValueError(f"refusing to use nonempty directory: {path}")
    else:
        path.mkdir(parents=True)


def _verify_download(path, expected):
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"missing download: {path}")
    if path.stat().st_size != expected["bytes"]:
        raise ValueError(f"wrong byte count for {path}")
    if md5_file(path) != expected["md5"]:
        raise ValueError(f"wrong MD5 for {path}")


def _download_range(url, path, start, end, attempts):
    path = Path(path)
    expected_length = end - start + 1
    for attempt in range(attempts):
        try:
            current_length = path.stat().st_size if path.exists() else 0
            if current_length == expected_length:
                return
            if current_length > expected_length:
                path.unlink()
                current_length = 0
            headers = {
                "User-Agent": "megahit-benchmark/1.0",
                "Range": f"bytes={start + current_length}-{end}",
            }
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=120) as response:
                if getattr(response, "status", 200) != 206:
                    raise IOError(f"server did not honor range {start}-{end}")
                with path.open("ab" if current_length else "wb") as output:
                    while current_length < expected_length:
                        chunk = response.read(
                            min(8 * 1024 * 1024, expected_length - current_length)
                        )
                        if not chunk:
                            break
                        output.write(chunk)
                        current_length += len(chunk)
            if current_length != expected_length:
                raise IOError(
                    f"incomplete range {start}-{end}: "
                    f"{current_length}/{expected_length} bytes"
                )
            return
        except (OSError, urllib.error.URLError) as error:
            if attempt + 1 == attempts:
                raise RuntimeError(f"range download failed {start}-{end}: {error}") from error
            time.sleep(min(2 ** attempt, 10))


def _download_file_parallel(url, path, expected, attempts, connections, chunk_size):
    path = Path(path)
    part = path.with_name(path.name + ".part")
    chunks_dir = path.with_name(path.name + ".chunks")
    if part.exists() and part.stat().st_size == expected["bytes"]:
        if md5_file(part) == expected["md5"]:
            os.replace(part, path)
            if chunks_dir.exists():
                shutil.rmtree(chunks_dir)
            return file_record(path)
        part.unlink()
        if chunks_dir.exists():
            shutil.rmtree(chunks_dir)
    if part.exists() and part.stat().st_size > expected["bytes"]:
        part.unlink()

    prefix_size = part.stat().st_size if part.exists() else 0
    if chunks_dir.exists():
        try:
            recorded_prefix = int((chunks_dir / "prefix").read_text())
        except (OSError, ValueError):
            recorded_prefix = -1
        if recorded_prefix != prefix_size:
            shutil.rmtree(chunks_dir)
    chunks_dir.mkdir(parents=True, exist_ok=True)
    (chunks_dir / "prefix").write_text(str(prefix_size))

    ranges = []
    for start in range(prefix_size, expected["bytes"], chunk_size):
        end = min(start + chunk_size - 1, expected["bytes"] - 1)
        ranges.append((start, end, chunks_dir / f"{start}-{end}"))
    range_attempts = max(attempts, 20)
    with concurrent.futures.ThreadPoolExecutor(max_workers=connections) as executor:
        futures = {
            executor.submit(
                _download_range, url, chunk_path, start, end, range_attempts
            ): (start, end)
            for start, end, chunk_path in ranges
        }
        for future in concurrent.futures.as_completed(futures):
            future.result()

    complete = path.with_name(path.name + ".complete")
    with complete.open("wb") as output:
        if part.exists():
            with part.open("rb") as prefix:
                shutil.copyfileobj(prefix, output, length=8 * 1024 * 1024)
        for _, _, chunk_path in ranges:
            with chunk_path.open("rb") as chunk:
                shutil.copyfileobj(chunk, output, length=8 * 1024 * 1024)
    _verify_download(complete, expected)
    os.replace(complete, path)
    if part.exists():
        part.unlink()
    shutil.rmtree(chunks_dir)
    return file_record(path)


def download_file(url, path, expected, attempts=5, connections=8, chunk_size=64 * 1024 * 1024):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        _verify_download(path, expected)
        return file_record(path)
    if connections > 1 and expected["bytes"] > chunk_size:
        return _download_file_parallel(
            url, path, expected, attempts, connections, chunk_size
        )

    part = path.with_name(path.name + ".part")
    for attempt in range(attempts):
        try:
            if part.exists() and part.stat().st_size == expected["bytes"]:
                if md5_file(part) == expected["md5"]:
                    os.replace(part, path)
                    return file_record(path)
                part.unlink()
            if part.exists() and part.stat().st_size > expected["bytes"]:
                part.unlink()

            offset = part.stat().st_size if part.exists() else 0
            headers = {"User-Agent": "megahit-benchmark/1.0"}
            if offset:
                headers["Range"] = f"bytes={offset}-"
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=120) as response:
                append = offset > 0 and getattr(response, "status", 200) == 206
                if not append:
                    offset = 0
                digest = hashlib.md5()
                if append:
                    with part.open("rb") as existing:
                        for chunk in iter(lambda: existing.read(8 * 1024 * 1024), b""):
                            digest.update(chunk)
                total = offset
                with part.open("ab" if append else "wb") as output:
                    while True:
                        chunk = response.read(8 * 1024 * 1024)
                        if not chunk:
                            break
                        output.write(chunk)
                        digest.update(chunk)
                        total += len(chunk)
                        if total > expected["bytes"]:
                            raise IOError(f"download exceeds expected size: {url}")
            if total != expected["bytes"]:
                raise IOError(
                    f"incomplete download for {url}: {total}/{expected['bytes']} bytes"
                )
            if digest.hexdigest() != expected["md5"]:
                raise IOError(f"MD5 mismatch for {url}")
            os.replace(part, path)
            return file_record(path)
        except (OSError, urllib.error.URLError) as error:
            if attempt + 1 == attempts:
                raise RuntimeError(f"download failed for {url}: {error}") from error
            time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


def _safe_member(member):
    name = PurePosixPath(member.name)
    return not name.is_absolute() and ".." not in name.parts


def _mate_info(name):
    match = re.match(
        r"^(?P<stem>.*)[_.-](?P<mate>[12])(?P<ext>\.(?:fastq|fq)(?:\.gz)?)$",
        PurePosixPath(name).name,
        re.IGNORECASE,
    )
    if not match:
        return None
    return match.group("stem"), int(match.group("mate")), match.group("ext")


def extract_fastq_pair(archive, destination, output_stem, member_names=None):
    destination = Path(destination)
    with tarfile.open(archive, "r:*") as package:
        members = package.getmembers()
        for member in members:
            if not _safe_member(member):
                raise ValueError(f"unsafe archive member: {member.name}")
        if member_names is None:
            fastq_members = [
                member
                for member in members
                if member.isfile() and _mate_info(member.name) is not None
            ]
            if len(fastq_members) != 2:
                raise ValueError(
                    f"expected exactly two FASTQ files with matching mate names, found {len(fastq_members)}"
                )
        else:
            if len(member_names) != 2:
                raise ValueError("expected exactly two selected archive members")
            fastq_members = []
            for name in member_names:
                selected = [member for member in members if member.name == name]
                if len(selected) != 1:
                    raise ValueError(f"expected exactly one archive member: {name}")
                if not selected[0].isfile():
                    raise ValueError(f"selected member is not a regular file: {name}")
                fastq_members.append(selected[0])
        infos = [_mate_info(member.name) for member in fastq_members]
        if member_names is not None:
            if any(info is None for info in infos):
                raise ValueError("selected archive member is not FASTQ")
            parents = {PurePosixPath(member.name).parent for member in fastq_members}
            if len(parents) != 1:
                raise ValueError("selected FASTQ pair must be in the same parent directory")
        if (
            {info[1] for info in infos} != {1, 2}
            or infos[0][0] != infos[1][0]
            or infos[0][2].lower() != infos[1][2].lower()
        ):
            raise ValueError("expected exactly two FASTQ files with matching _1/_2 names")

        destination.mkdir(parents=True, exist_ok=True)
        outputs = {}
        for member, info in zip(fastq_members, infos):
            _, mate, extension = info
            target = destination / f"{output_stem}_{mate}{extension}"
            temporary = target.with_name(target.name + ".part")
            source = package.extractfile(member)
            if source is None:
                raise ValueError(f"cannot extract archive member: {member.name}")
            with source, temporary.open("wb") as output:
                shutil.copyfileobj(source, output, length=8 * 1024 * 1024)
            os.replace(temporary, target)
            outputs[mate] = target
    return outputs[1], outputs[2]


def _open_text(path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="ascii", newline="")
    if path.suffix == ".bz2":
        return bz2.open(path, "rt", encoding="ascii", newline="")
    return path.open("rt", encoding="ascii", newline="")


def _fastq_records(handle, path):
    while True:
        header = handle.readline()
        if header == "":
            return
        sequence = handle.readline()
        plus = handle.readline()
        quality = handle.readline()
        if not sequence or not plus or not quality:
            raise ValueError(f"truncated FASTQ record in {path}")
        if not header.startswith("@"):
            raise ValueError(f"invalid FASTQ header in {path}: {header.rstrip()}")
        if not plus.startswith("+"):
            raise ValueError(f"invalid FASTQ separator in {path}")
        sequence = sequence.strip()
        quality = quality.rstrip("\r\n")
        if len(sequence) != len(quality):
            raise ValueError(
                f"truncated FASTQ record or sequence/quality length mismatch in {path}"
            )
        yield header[1:].strip(), sequence


def _read_token(header):
    return header.split()[0] if header.split() else ""


def _mate_base(token, mate):
    for suffix in (f"/{mate}", f".{mate}"):
        if token.endswith(suffix):
            return token[:-2]
    return token


def validate_fastq_pair(path1, path2, expected):
    path1, path2 = Path(path1), Path(path2)
    pairs = 0
    bases = 0
    minimum = None
    maximum = 0
    lengths = {"forward": {}, "reverse": {}}
    with _open_text(path1) as left, _open_text(path2) as right:
        left_records = _fastq_records(left, path1)
        right_records = _fastq_records(right, path2)
        for pair_number, records in enumerate(
            itertools.zip_longest(left_records, right_records), start=1
        ):
            first, second = records
            if first is None or second is None:
                raise ValueError(f"different pair counts in {path1} and {path2}")
            first_id = _read_token(first[0])
            second_id = _read_token(second[0])
            if first_id != second_id and _mate_base(first_id, 1) != _mate_base(
                second_id, 2
            ):
                raise ValueError(f"mismatched read IDs at pair {pair_number}")
            pairs += 1
            for role, sequence in zip(("forward", "reverse"), (first[1], second[1])):
                length = len(sequence)
                bases += length
                minimum = length if minimum is None else min(minimum, length)
                maximum = max(maximum, length)
                counts = lengths[role]
                counts[str(length)] = counts.get(str(length), 0) + 1
    if pairs == 0:
        raise ValueError("empty FASTQ pair")
    if "pairs" in expected and pairs != expected["pairs"]:
        raise ValueError(f"expected {expected['pairs']} pairs, found {pairs}")
    if "bases" in expected and bases != expected["bases"]:
        raise ValueError(f"expected {expected['bases']} bases, found {bases}")
    return {
        "pairs": pairs,
        "bases": bases,
        "read_count": pairs * 2,
        "min_read_length": minimum,
        "max_read_length": maximum,
        "read_lengths": lengths,
        "forward": file_record(path1),
        "reverse": file_record(path2),
    }


def fasta_stats(path):
    lengths = []
    gc_count = 0
    current_length = 0
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if current_length:
                    lengths.append(current_length)
                    current_length = 0
                continue
            sequence = line.strip().upper()
            current_length += len(sequence)
            gc_count += sequence.count("G") + sequence.count("C")
    if current_length:
        lengths.append(current_length)
    total = sum(lengths)
    n50 = 0
    cumulative = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative * 2 >= total:
            n50 = length
            break
    return {
        "sequences": len(lengths),
        "bases": total,
        "longest": max(lengths, default=0),
        "n50": n50,
        "gc_percent": round(100 * gc_count / total, 6) if total else 0.0,
    }


def _gunzip(source, target):
    target = Path(target)
    temporary = target.with_name(target.name + ".part")
    with gzip.open(source, "rb") as compressed, temporary.open("wb") as output:
        shutil.copyfileobj(compressed, output, length=8 * 1024 * 1024)
    os.replace(temporary, target)


def load_manifest():
    return json.loads(MANIFEST_PATH.read_text())


def prepare():
    manifest = load_manifest()
    provenance = {"manifest_sha256": sha256_file(MANIFEST_PATH), "datasets": {}}
    for name, dataset in manifest.items():
        dataset_dir = DATA_DIR / name
        dataset_dir.mkdir(parents=True, exist_ok=True)
        accession = dataset["accession"]
        if "archive" in dataset:
            archive_spec = dataset["archive"]
            archive_path = dataset_dir / archive_spec["filename"]
            download_file(archive_spec["url"], archive_path, archive_spec)
            first, second = extract_fastq_pair(
                archive_path, dataset_dir, accession
            )
        else:
            first = dataset_dir / f"{accession}_1.fastq.gz"
            second = dataset_dir / f"{accession}_2.fastq.gz"
            for path, spec in zip((first, second), dataset["reads"]):
                download_file(spec["url"], path, spec)

        stats = validate_fastq_pair(first, second, dataset["expected"])
        reference_spec = dataset["reference"]
        reference_gz = DATA_DIR / "references" / reference_spec["filename"]
        download_file(reference_spec["url"], reference_gz, reference_spec)
        reference = reference_gz.with_suffix("")
        _gunzip(reference_gz, reference)
        provenance["datasets"][name] = {
            "accession": accession,
            "reads": stats,
            "reference": {
                **file_record(reference_gz),
                "decompressed": file_record(reference),
                "stats": fasta_stats(reference),
            },
        }
        write_json(PROVENANCE_PATH, provenance)
        print(
            f"{name}: {stats['pairs']} pairs, {stats['bases']} bases, "
            f"max read length {stats['max_read_length']}"
        )
    return provenance


def parse_macos_time(text):
    wall = re.search(r"([0-9.]+)\s+real\s+([0-9.]+)\s+user\s+([0-9.]+)\s+sys", text)
    rss = re.search(r"([0-9]+)\s+maximum resident set size", text)
    if not wall:
        raise ValueError("missing real/user/sys timing")
    if not rss:
        raise ValueError("missing maximum resident set size")
    return {
        "wall_seconds": float(wall.group(1)),
        "user_seconds": float(wall.group(2)),
        "system_seconds": float(wall.group(3)),
        "max_rss_bytes": int(rss.group(1)),
    }


def _command_output(command):
    return subprocess.check_output(command, cwd=ROOT, text=True).strip()


def record_build_provenance(run_set):
    run_root = RESULTS_DIR / run_set
    run_root.mkdir(parents=True, exist_ok=True)
    binary_names = ("megahit_core", "megahit_core_popcnt", "megahit_core_no_hw_accel")
    binaries = {
        name: file_record(BUILD_DIR / name) for name in binary_names
    }
    cache_values = {}
    cache_path = BUILD_DIR / "CMakeCache.txt"
    for line in cache_path.read_text().splitlines():
        if line.startswith(
            (
                "CMAKE_BUILD_TYPE:",
                "CMAKE_C_COMPILER:",
                "CMAKE_CXX_COMPILER:",
                "CMAKE_CXX_FLAGS:",
                "CMAKE_CXX_FLAGS_RELEASE:",
                "OpenMP_CXX_FLAGS:",
                "OpenMP_omp_LIBRARY:",
            )
        ):
            key, value = line.split("=", 1)
            cache_values[key] = value
    diff = subprocess.check_output(
        ["git", "diff", "--binary", "HEAD", "--", "src", "CMakeLists.txt"],
        cwd=ROOT,
    )
    effective_compile_flags = {}
    for target in binary_names:
        flags_path = BUILD_DIR / "CMakeFiles" / f"{target}.dir/flags.make"
        flags = flags_path.read_text()
        if "-mcpu=apple-m3" not in flags:
            raise ValueError(f"effective compile flags lack -mcpu=apple-m3: {flags_path}")
        effective_compile_flags[target] = flags
    configure_command = [
        "cmake", "-S", ".", "-B", "release",
        "-DCMAKE_BUILD_TYPE=Release",
        "-DCMAKE_C_COMPILER=/opt/homebrew/opt/llvm/bin/clang",
        "-DCMAKE_CXX_COMPILER=/opt/homebrew/opt/llvm/bin/clang++",
        "-DCMAKE_CXX_FLAGS=-I/opt/homebrew/opt/libomp/include -mcpu=apple-m3",
        "-DCMAKE_CXX_FLAGS_RELEASE=-O3 -DNDEBUG",
        "-DCMAKE_EXE_LINKER_FLAGS=-L/opt/homebrew/opt/libomp/lib -Wl,-rpath,/opt/homebrew/opt/libomp/lib",
        "-DOpenMP_CXX_FLAGS=-Xpreprocessor -fopenmp",
        "-DOpenMP_CXX_LIB_NAMES=omp",
        "-DOpenMP_omp_LIBRARY=/opt/homebrew/opt/libomp/lib/libomp.dylib",
    ]
    provenance = {
        "commands": {
            "configure": configure_command,
            "build": ["cmake", "--build", "release", "--parallel", "32"],
            "simple_test": [
                "cmake", "--build", "release", "--target", "simple_test",
                "--parallel", "1",
            ],
        },
        "openmp_environment": {
            key: os.environ.get(key)
            for key in ("OMP_DYNAMIC", "OMP_NUM_THREADS", "OMP_PROC_BIND", "OMP_PLACES")
        },
        "harness": {
            name: file_record(BENCHMARK_DIR / name)
            for name in (
                "benchmark.py", "datasets.json", "test_benchmark.py",
                "test_determinism.py", "test_build.py",
            )
        },
        "git_commit": _command_output(["git", "rev-parse", "HEAD"]),
        "source_diff_sha256": hashlib.sha256(diff).hexdigest(),
        "binaries": binaries,
        "effective_compile_flags": effective_compile_flags,
        "cmake_cache": cache_values,
        "compiler": _command_output(
            ["/opt/homebrew/opt/llvm/bin/clang++", "--version"]
        ).splitlines()[0],
        "cmake": _command_output(["cmake", "--version"]).splitlines()[0],
        "python": sys.version,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpu": _command_output(["sysctl", "-n", "machdep.cpu.brand_string"]),
        "physical_cpus": int(_command_output(["sysctl", "-n", "hw.physicalcpu"])),
        "memory_bytes": int(_command_output(["sysctl", "-n", "hw.memsize"])),
        "simple_test_log": file_record(ROOT / "build/logs/release-simple-test.log"),
    }
    write_json(run_root / "build-provenance.json", provenance)
    return provenance


def benchmark_environment(threads):
    fixed_environment = {
        "MEGAHIT_NUM_MERCY_FACTOR": "1.0",
        "OMP_DYNAMIC": "FALSE",
        "OMP_NUM_THREADS": str(threads),
        "PYTHONHASHSEED": "0",
        "LC_ALL": "C",
        "TZ": "UTC",
    }
    environment = os.environ.copy()
    environment.update(fixed_environment)
    recorded_environment = dict(fixed_environment)
    for key in ("OMP_PROC_BIND", "OMP_PLACES", "OMP_WAIT_POLICY", "OMP_SCHEDULE"):
        if environment.get(key) is not None:
            recorded_environment[key] = environment[key]
    return environment, recorded_environment


def run_single(run_root, dataset_name, dataset, label, threads):
    dataset_root = run_root / dataset_name
    run_dir = dataset_root / label
    ensure_fresh_directory(run_dir)
    scratch = SCRATCH_DIR / run_root.name / dataset_name / label
    ensure_fresh_directory(scratch)
    accession = dataset["accession"]
    first_read, second_read = prepared_read_paths(dataset_name, accession)
    executable = BUILD_DIR / "megahit"
    output_dir = run_dir / "megahit_out"
    time_path = run_dir / "time.txt"
    command = [
        "/usr/bin/time",
        "-l",
        "-o",
        str(time_path),
        str(executable),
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
        "68719476736",
        "--k-list",
        dataset["k_list"],
        "-t",
        str(threads),
    ]
    environment, fixed_environment = benchmark_environment(threads)
    write_json(
        run_dir / "command.json",
        {
            "command": command,
            "environment": fixed_environment,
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
            f"MEGAHIT failed for {dataset_name}/{label}; see {run_dir / 'driver.log'}"
        )
    source_final = output_dir / "final.contigs.fa"
    if not source_final.is_file():
        raise ValueError(f"missing MEGAHIT output: {source_final}")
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
        f"RSS {metrics['max_rss_bytes'] / 2**30:.2f} GiB"
    )
    return metrics


def _docker_command(run_dir, reference, dataset_name):
    command = [
        "docker",
        "run",
        "--rm",
        "--platform",
        "linux/amd64",
        "-e",
        "LC_ALL=C",
        "-e",
        "TZ=UTC",
        "-e",
        "PYTHONHASHSEED=0",
        "-v",
        f"{run_dir.resolve()}:/work",
        "-v",
        f"{reference.resolve()}:/reference.fna:ro",
        "-w",
        "/work",
        QUAST_IMAGE,
        "quast.py",
        "/work/final.contigs.fa",
        "-r",
        "/reference.fna",
        "-o",
        "/work/quast",
        "-t",
        "8",
        "--no-html",
        "--no-icarus",
        "--no-plots",
    ]
    if dataset_name == "yeast":
        command.append("--eukaryote")
    return command


def ensure_quast(run_root):
    version_path = run_root / "quast-version.txt"
    if version_path.exists():
        return
    command = [
        "docker",
        "run",
        "--rm",
        "--platform",
        "linux/amd64",
        QUAST_IMAGE,
        "quast.py",
        "--version",
    ]
    completed = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
    version_path.write_text(completed.stdout + completed.stderr)
    if completed.returncode or "5.3.0" not in completed.stdout + completed.stderr:
        raise RuntimeError(f"QUAST 5.3.0 validation failed: {version_path}")


def run_quast(run_root, dataset_name, run_dir, provenance_path=None):
    if (run_dir / "quast").exists():
        raise ValueError(f"refusing to overwrite {run_dir / 'quast'}")
    path = PROVENANCE_PATH if provenance_path is None else Path(provenance_path)
    input_provenance = json.loads(path.read_text())
    reference = _record_path(
        input_provenance["datasets"][dataset_name]["reference"]["decompressed"]
    )
    command = _docker_command(run_dir, reference, dataset_name)
    write_json(run_dir / "quast-command.json", {"command": command})
    with (run_dir / "quast.log").open("wb") as log:
        completed = subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    if completed.returncode:
        raise RuntimeError(f"QUAST failed for {run_dir}; see {run_dir / 'quast.log'}")
    if not (run_dir / "quast/report.tsv").is_file():
        raise ValueError(f"missing QUAST report for {run_dir}")


def final_run_dirs(run_root, dataset_name):
    return [run_root / dataset_name / f"final-{index}" for index in (1, 2, 3)]


def assert_identical(run_dirs):
    if len(run_dirs) < 2:
        raise ValueError("at least two runs are required")
    run_dirs = [Path(path) for path in run_dirs]
    final_paths = [path / "final.contigs.fa" for path in run_dirs]
    for path in final_paths:
        if not path.is_file():
            raise ValueError(f"missing final.contigs.fa: {path}")
        if fasta_stats(path)["sequences"] == 0:
            raise ValueError(f"empty final.contigs.fa: {path}")
    hashes = [sha256_file(path) for path in final_paths]
    if len(set(hashes)) != 1:
        raise ValueError(f"final.contigs.fa hashes differ: {hashes}")

    report_paths = [path / "quast/report.tsv" for path in run_dirs]
    existing = [path.is_file() for path in report_paths]
    if any(existing) and not all(existing):
        raise ValueError("missing quast/report.tsv in at least one run")
    if all(existing):
        report_hashes = [sha256_file(path) for path in report_paths]
        if len(set(report_hashes)) != 1:
            raise ValueError(f"quast/report.tsv hashes differ: {report_hashes}")


def intermediate_hashes(run_dir):
    root = run_dir / "megahit_out/intermediate_contigs"
    if not root.is_dir():
        return {}
    return {
        path.name: sha256_file(path)
        for path in sorted(root.glob("*.fa"))
        if path.is_file()
    }


def verify_run_set(run_set, require_quast=True):
    run_root = RESULTS_DIR / run_set
    manifest = load_manifest()
    results = {"run_set": run_set, "datasets": {}, "passed": True}
    for dataset_name in manifest:
        runs = final_run_dirs(run_root, dataset_name)
        if require_quast:
            for run in runs:
                if not (run / "quast/report.tsv").is_file():
                    raise ValueError(f"missing quast/report.tsv: {run}")
        assert_identical(runs)
        final_hash = sha256_file(runs[0] / "final.contigs.fa")
        quast_hash = (
            sha256_file(runs[0] / "quast/report.tsv")
            if (runs[0] / "quast/report.tsv").is_file()
            else None
        )
        results["datasets"][dataset_name] = {
            "passed": True,
            "runs": [str(run.relative_to(ROOT)) for run in runs],
            "final_sha256": final_hash,
            "quast_sha256": quast_hash,
            "final_stats": fasta_stats(runs[0] / "final.contigs.fa"),
            "intermediate_hashes": {
                str(run.name): intermediate_hashes(run) for run in runs
            },
        }
        print(
            f"{dataset_name}: PASS final={final_hash} "
            f"quast={quast_hash or 'PENDING'}"
        )
    write_json(run_root / "verification.json", results)
    return results


def execute(run_set):
    if not PROVENANCE_PATH.exists():
        raise ValueError("run prepare before execute")
    if not (BUILD_DIR / "megahit").exists():
        raise ValueError(f"missing native binary: {BUILD_DIR / 'megahit'}")
    run_root = RESULTS_DIR / run_set
    if run_root.exists() and any(
        path.name != "build-provenance.json" for path in run_root.iterdir()
    ):
        raise ValueError(f"refusing to use nonempty directory: {run_root}")
    run_root.mkdir(parents=True, exist_ok=True)
    if not (run_root / "build-provenance.json").exists():
        record_build_provenance(run_set)
    manifest = load_manifest()
    input_provenance = json.loads(PROVENANCE_PATH.read_text())
    validate_execution_provenance(
        run_root, manifest, input_provenance, MANIFEST_PATH
    )
    ensure_quast(run_root)
    selection = {"run_set": run_set, "datasets": {}}
    for dataset_name, dataset in manifest.items():
        tuning = []
        for threads in THREAD_COUNTS:
            metrics = run_single(
                run_root, dataset_name, dataset, f"threads-{threads}", threads
            )
            tuning.append(
                {
                    "threads": threads,
                    "wall_seconds": metrics["wall_seconds"],
                    "max_rss_bytes": metrics["max_rss_bytes"],
                    "final_sha256": metrics["final_sha256"],
                    "run_directory": metrics["run_directory"],
                }
            )
        selected = min(tuning, key=lambda item: (item["wall_seconds"], item["threads"]))
        dataset_root = run_root / dataset_name
        selected_run = dataset_root / f"threads-{selected['threads']}"
        final_one = dataset_root / "final-1"
        selected_run.rename(final_one)
        selected_run.symlink_to(final_one.name, target_is_directory=True)
        for repetition in (2, 3):
            run_single(
                run_root,
                dataset_name,
                dataset,
                f"final-{repetition}",
                selected["threads"],
            )
        selection["datasets"][dataset_name] = {
            "selected_threads": selected["threads"],
            "tuning": tuning,
        }
        write_json(run_root / "selection.json", selection)
        for run_dir in final_run_dirs(run_root, dataset_name):
            run_quast(run_root, dataset_name, run_dir)
    verify_run_set(run_set, require_quast=True)
    scratch = SCRATCH_DIR / run_set
    if scratch.exists():
        shutil.rmtree(scratch)


def read_quast_report(path):
    with Path(path).open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header is None or len(header) != 2 or header[0] != "Assembly":
            raise ValueError(f"expected one QUAST assembly column in {path}")
        metrics = {}
        for row in reader:
            if len(row) != 2:
                raise ValueError(f"invalid QUAST metric row in {path}: {row}")
            metrics[row[0]] = row[1]
    return metrics


def _distribution(values):
    return {
        "min": min(values),
        "median": statistics.median(values),
        "max": max(values),
    }


def report(run_set):
    verification = verify_run_set(run_set, require_quast=True)
    run_root = RESULTS_DIR / run_set
    selection = json.loads((run_root / "selection.json").read_text())
    input_provenance = json.loads(PROVENANCE_PATH.read_text())
    build_provenance = json.loads((run_root / "build-provenance.json").read_text())
    manifest = load_manifest()
    summary = {
        "run_set": run_set,
        "build": build_provenance,
        "inputs": input_provenance,
        "datasets": {},
    }
    for dataset_name in manifest:
        runs = final_run_dirs(run_root, dataset_name)
        metrics = [json.loads((run / "metrics.json").read_text()) for run in runs]
        quality = read_quast_report(runs[0] / "quast/report.tsv")
        selected = selection["datasets"][dataset_name]
        summary["datasets"][dataset_name] = {
            "accession": manifest[dataset_name]["accession"],
            "selected_threads": selected["selected_threads"],
            "wall_seconds": _distribution([m["wall_seconds"] for m in metrics]),
            "max_rss_bytes": _distribution([m["max_rss_bytes"] for m in metrics]),
            "final_sha256": verification["datasets"][dataset_name]["final_sha256"],
            "quast_sha256": verification["datasets"][dataset_name]["quast_sha256"],
            "tuning": selected["tuning"],
            "quality": quality,
        }
    write_json(run_root / "summary.json", summary)

    quality_keys = [
        "# contigs",
        "Total length",
        "Largest contig",
        "N50",
        "NG50",
        "L50",
        "GC (%)",
        "Genome fraction (%)",
        "# misassemblies",
        "# unaligned contigs",
        "# mismatches per 100 kbp",
        "# indels per 100 kbp",
        "# N's per 100 kbp",
        "Duplication ratio",
    ]
    columns = [
        "dataset",
        "accession",
        "threads",
        "wall_median_seconds",
        "wall_min_seconds",
        "wall_max_seconds",
        "max_rss_gib",
        "final_sha256",
    ] + quality_keys
    with (run_root / "summary.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for dataset_name, data in summary["datasets"].items():
            row = {
                "dataset": dataset_name,
                "accession": data["accession"],
                "threads": data["selected_threads"],
                "wall_median_seconds": data["wall_seconds"]["median"],
                "wall_min_seconds": data["wall_seconds"]["min"],
                "wall_max_seconds": data["wall_seconds"]["max"],
                "max_rss_gib": data["max_rss_bytes"]["max"] / 2**30,
                "final_sha256": data["final_sha256"],
            }
            row.update({key: data["quality"].get(key, "NA") for key in quality_keys})
            writer.writerow(row)

    lines = [
        f"# Benchmark report: {run_set}",
        "",
        "All final FASTA and QUAST TSV outputs are byte-identical across three runs.",
        "",
        "| Dataset | Threads | Median wall (s) | Peak RSS (GiB) | Contigs | Total length | N50 | Genome fraction (%) | Misassemblies |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for name, data in summary["datasets"].items():
        quality = data["quality"]
        lines.append(
            f"| {name} | {data['selected_threads']} | "
            f"{data['wall_seconds']['median']:.2f} | "
            f"{data['max_rss_bytes']['max'] / 2**30:.2f} | "
            f"{quality.get('# contigs', 'NA')} | {quality.get('Total length', 'NA')} | "
            f"{quality.get('N50', 'NA')} | {quality.get('Genome fraction (%)', 'NA')} | "
            f"{quality.get('# misassemblies', 'NA')} |"
        )
    lines.extend(["", "## Thread tuning", ""])
    for name, data in summary["datasets"].items():
        lines.extend([f"### {name}", "", "| Threads | Wall (s) | Peak RSS (GiB) |", "|---:|---:|---:|"])
        for tuning in data["tuning"]:
            lines.append(
                f"| {tuning['threads']} | {tuning['wall_seconds']:.2f} | "
                f"{tuning['max_rss_bytes'] / 2**30:.2f} |"
            )
        lines.append("")
    lines.extend(
        [
            "## Reproducibility hashes",
            "",
            "| Dataset | Final FASTA SHA256 | QUAST TSV SHA256 |",
            "|---|---|---|",
        ]
    )
    for name, data in summary["datasets"].items():
        lines.append(
            f"| {name} | `{data['final_sha256']}` | `{data['quast_sha256']}` |"
        )
    lines.extend(
        [
            "",
            "Full machine-readable metrics are in `summary.json` and `summary.tsv`.",
            "Build provenance is in `build-provenance.json`; per-run commands, logs, and QUAST reports are in the dataset directories.",
            "",
        ]
    )
    (run_root / "REPORT.md").write_text("\n".join(lines))
    print(f"report: {run_root / 'REPORT.md'}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser("prepare")
    for command in ("execute", "verify", "report"):
        command_parser = subparsers.add_parser(command)
        command_parser.add_argument("--run-set", required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "prepare":
            prepare()
        elif args.command == "execute":
            execute(args.run_set)
        elif args.command == "verify":
            verify_run_set(args.run_set)
        elif args.command == "report":
            report(args.run_set)
    except (OSError, RuntimeError, ValueError, subprocess.SubprocessError) as error:
        print(f"benchmark: error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
