import gzip
import hashlib
import io
import json
import os
import tarfile
import tempfile
import threading
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from unittest import mock

from benchmark import benchmark as bh
from benchmark import rust_benchmark as rb


class RustBaselineInputTests(unittest.TestCase):
    def test_compressed_and_decompressed_reference_hashes_use_file_record_shape(self):
        datasets = {
            "sample": {
                "reads": {
                    "forward": {"sha256": "forward"},
                    "reverse": {"sha256": "reverse"},
                },
                "reference": {
                    "path": "reference.fa.gz",
                    "sha256": "compressed",
                    "decompressed": {
                        "path": "reference.fa",
                        "sha256": "decompressed",
                    },
                },
            }
        }
        prepared = {"manifest_sha256": "manifest", "datasets": datasets}
        baseline = {
            "run_set": rb.BASELINE_RUN_SET,
            "inputs": {
                "manifest_sha256": "manifest",
                "datasets": json.loads(json.dumps(datasets)),
            },
        }
        rb.validate_baseline_inputs(prepared, baseline)
        baseline["inputs"]["datasets"]["sample"]["reference"]["decompressed"][
            "sha256"
        ] = "wrong"
        with self.assertRaisesRegex(ValueError, "sample.*references differ"):
            rb.validate_baseline_inputs(prepared, baseline)


class RustAcceptanceTests(unittest.TestCase):
    def test_speed_failure_preserves_both_dataset_reports(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline_dir = root / "baseline"
            results_dir = root / "results"
            run_root = results_dir / "case"
            datasets = {"ecoli": {}, "yeast": {}}
            baseline = {"datasets": {}}
            for name, ratio in (("ecoli", 2.0), ("yeast", 0.5)):
                final = b">k1\nACGT\n"
                quast = b"metric\tvalue\ncontigs\t1\n"
                expected = {
                    "accession": name,
                    "selected_threads": 32,
                    "final_sha256": hashlib.sha256(final).hexdigest(),
                    "quast_sha256": hashlib.sha256(quast).hexdigest(),
                }
                baseline["datasets"][name] = expected
                for group, wall in ((baseline_dir, 1.0), (run_root, ratio)):
                    for repetition in (1, 2, 3):
                        run = group / name / f"final-{repetition}"
                        run.joinpath(
                            "megahit_out", "intermediate_contigs"
                        ).mkdir(parents=True)
                        (run / "final.contigs.fa").write_bytes(final)
                        (run / "quast").mkdir()
                        (run / "quast/report.tsv").write_bytes(quast)
                        (run / "metrics.json").write_text(
                            json.dumps({"wall_seconds": wall, "max_rss_bytes": 100})
                        )
            (baseline_dir / "summary.json").write_text(json.dumps(baseline))
            provenance = root / "provenance.json"
            provenance.write_text("{}")
            with (
                mock.patch.object(rb, "ROOT", root),
                mock.patch.object(rb, "BASELINE_DIR", baseline_dir),
                mock.patch.object(rb, "RESULTS_DIR", results_dir),
                mock.patch.object(rb, "PROVENANCE_PATH", provenance),
                mock.patch.object(rb, "load_manifest", return_value=datasets),
                mock.patch.object(rb, "validate_execution_provenance"),
                mock.patch.object(rb, "validate_baseline_inputs"),
            ):
                with self.assertRaisesRegex(ValueError, "ecoli.*2.000000"):
                    rb.verify("case")
            report = json.loads((run_root / "summary.json").read_text())
            self.assertFalse(report["passed"])
            self.assertFalse(report["datasets"]["ecoli"]["passed"])
            self.assertTrue(report["datasets"]["yeast"]["passed"])
            self.assertEqual(
                report["datasets"]["yeast"]["median_wall_ratio"], 0.5
            )
            self.assertTrue((run_root / "verification.json").is_file())
            self.assertTrue((run_root / "REPORT.md").is_file())


class ChecksumTests(unittest.TestCase):
    def test_sha256_file_matches_known_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.txt"
            path.write_bytes(b"abc")
            self.assertEqual(
                bh.sha256_file(path),
                "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
            )


class DownloadTests(unittest.TestCase):
    def test_parallel_download_resumes_prefix_and_ranges(self):
        payload = bytes((index * 17) % 251 for index in range(4096))

        class Handler(BaseHTTPRequestHandler):
            def do_GET(self):
                match = __import__("re").fullmatch(
                    r"bytes=(\d+)-(\d+)", self.headers.get("Range", "")
                )
                if not match:
                    self.send_error(400, "expected a bounded range")
                    return
                start, end = map(int, match.groups())
                body = payload[start : end + 1]
                self.send_response(206)
                self.send_header("Content-Length", str(len(body)))
                self.send_header(
                    "Content-Range", f"bytes {start}-{end}/{len(payload)}"
                )
                self.end_headers()
                self.wfile.write(body)

            def log_message(self, format, *args):
                pass

        server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        server.daemon_threads = True
        server.block_on_close = False
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            with tempfile.TemporaryDirectory() as tmp:
                target = Path(tmp) / "reads.bin"
                target.with_name(target.name + ".part").write_bytes(payload[:300])
                url = f"http://127.0.0.1:{server.server_port}/reads.bin"
                bh.download_file(
                    url,
                    target,
                    {
                        "bytes": len(payload),
                        "md5": hashlib.md5(payload).hexdigest(),
                    },
                    connections=4,
                    chunk_size=1024,
                )
                self.assertEqual(target.read_bytes(), payload)
                self.assertFalse(target.with_name(target.name + ".chunks").exists())
        finally:
            server.shutdown()
            server.server_close()
            thread.join()


class FastqTests(unittest.TestCase):
    @staticmethod
    def _records(*records):
        return "".join(
            f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n"
            for name, sequence in records
        )

    def _write_pair(self, root, left, right, compress=False):
        first = root / ("reads_1.fastq.gz" if compress else "reads_1.fastq")
        second = root / ("reads_2.fastq.gz" if compress else "reads_2.fastq")
        if compress:
            with gzip.open(first, "wt") as handle:
                handle.write(left)
            with gzip.open(second, "wt") as handle:
                handle.write(right)
        else:
            first.write_text(left)
            second.write_text(right)
        return first, second

    def test_validate_fastq_pair_counts_pairs_bases_and_lengths(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = self._write_pair(
                Path(tmp),
                self._records(("run.1.1", "ACGT"), ("run.2.1", "AC")),
                self._records(("run.1.2", "TGCA"), ("run.2.2", "G")),
                compress=True,
            )
            stats = bh.validate_fastq_pair(
                first, second, {"pairs": 2, "bases": 11}
            )
            self.assertEqual(stats["pairs"], 2)
            self.assertEqual(stats["bases"], 11)
            self.assertEqual(stats["read_count"], 4)
            self.assertEqual(stats["max_read_length"], 4)
            self.assertEqual(stats["min_read_length"], 1)

    def test_validate_fastq_pair_rejects_mismatched_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = self._write_pair(
                Path(tmp),
                self._records(("sample-a/1", "ACGT")),
                self._records(("sample-b/2", "TGCA")),
            )
            with self.assertRaisesRegex(ValueError, "mismatched read IDs"):
                bh.validate_fastq_pair(first, second, {"pairs": 1})

    def test_validate_fastq_pair_rejects_unequal_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = self._write_pair(
                Path(tmp),
                self._records(("a/1", "A"), ("b/1", "C")),
                self._records(("a/2", "T")),
            )
            with self.assertRaisesRegex(ValueError, "different pair counts"):
                bh.validate_fastq_pair(first, second, {})

    def test_validate_fastq_pair_rejects_wrong_expected_base_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            first, second = self._write_pair(
                Path(tmp),
                self._records(("a/1", "AC")),
                self._records(("a/2", "TG")),
            )
            with self.assertRaisesRegex(ValueError, "expected 5 bases"):
                bh.validate_fastq_pair(
                    first, second, {"pairs": 1, "bases": 5}
                )

    def test_validate_fastq_pair_rejects_truncated_record(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = root / "reads_1.fastq"
            second = root / "reads_2.fastq"
            first.write_text("@a/1\nACGT\n+\nIII")
            second.write_text("@a/2\nTGCA\n+\nIIII\n")
            with self.assertRaisesRegex(ValueError, "truncated FASTQ record"):
                bh.validate_fastq_pair(first, second, {})


class ArchiveTests(unittest.TestCase):
    @staticmethod
    def _archive(path, names):
        with tarfile.open(path, "w:gz") as archive:
            for name in names:
                payload = b"@read\nAC\n+\nII\n"
                member = tarfile.TarInfo(name)
                member.size = len(payload)
                archive.addfile(member, io.BytesIO(payload))

    def test_extract_fastq_pair_extracts_one_unambiguous_pair(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive = root / "reads.tar.gz"
            self._archive(archive, ["lane/reads_1.fastq", "lane/reads_2.fastq"])
            first, second = bh.extract_fastq_pair(
                archive, root / "out", "ERR_TEST"
            )
            self.assertEqual(first.name, "ERR_TEST_1.fastq")
            self.assertEqual(second.name, "ERR_TEST_2.fastq")
            self.assertTrue(first.exists())
            self.assertTrue(second.exists())

    def test_extract_fastq_pair_rejects_ambiguous_members(self):
        with tempfile.TemporaryDirectory() as tmp:
            archive = Path(tmp) / "reads.tar.gz"
            self._archive(
                archive,
                ["a_1.fastq", "a_2.fastq", "b_1.fastq", "b_2.fastq"],
            )
            with self.assertRaisesRegex(ValueError, "exactly two FASTQ"):
                bh.extract_fastq_pair(archive, Path(tmp) / "out", "ERR_TEST")

    def test_extract_fastq_pair_rejects_path_traversal(self):
        with tempfile.TemporaryDirectory() as tmp:
            archive = Path(tmp) / "reads.tar.gz"
            self._archive(archive, ["../reads_1.fastq", "reads_2.fastq"])
            with self.assertRaisesRegex(ValueError, "unsafe archive member"):
                bh.extract_fastq_pair(archive, Path(tmp) / "out", "ERR_TEST")


class RunDirectoryTests(unittest.TestCase):
    def test_ensure_fresh_directory_refuses_nonempty_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "run"
            path.mkdir()
            (path / "stale.txt").write_text("old")
            with self.assertRaisesRegex(ValueError, "nonempty"):
                bh.ensure_fresh_directory(path)

    def test_ensure_fresh_directory_creates_missing_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "new" / "run"
            bh.ensure_fresh_directory(path)
            self.assertTrue(path.is_dir())


class IdentityTests(unittest.TestCase):
    def _run(self, root, name, fasta=b">k1\nACGT\n", report=b"Assembly\tfinal\nN50\t4\n"):
        run = root / name
        run.mkdir()
        (run / "final.contigs.fa").write_bytes(fasta)
        (run / "quast").mkdir()
        (run / "quast" / "report.tsv").write_bytes(report)
        return run

    def test_assert_identical_accepts_matching_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            runs = [self._run(root, f"run-{index}") for index in range(3)]
            self.assertIsNone(bh.assert_identical(runs))

    def test_assert_identical_rejects_changed_fasta_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            runs = [self._run(root, "run-1"), self._run(root, "run-2")]
            (runs[1] / "final.contigs.fa").write_bytes(b">k1\nAGGT\n")
            with self.assertRaisesRegex(ValueError, "final.contigs.fa"):
                bh.assert_identical(runs)

    def test_assert_identical_rejects_changed_quast_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            runs = [self._run(root, "run-1"), self._run(root, "run-2")]
            (runs[1] / "quast" / "report.tsv").write_bytes(
                b"Assembly\tfinal\nN50\t5\n"
            )
            with self.assertRaisesRegex(ValueError, "report.tsv"):
                bh.assert_identical(runs)

    def test_assert_identical_rejects_missing_fasta(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            runs = [self._run(root, "run-1"), self._run(root, "run-2")]
            (runs[1] / "final.contigs.fa").unlink()
            with self.assertRaisesRegex(ValueError, "missing"):
                bh.assert_identical(runs)


class ResourceParsingTests(unittest.TestCase):
    def test_parse_macos_time_extracts_wall_cpu_and_rss(self):
        text = (
            "       12.34 real         5.67 user         1.89 sys\n"
            "  123456789  maximum resident set size\n"
            "         0  average shared memory size\n"
        )
        self.assertEqual(
            bh.parse_macos_time(text),
            {
                "wall_seconds": 12.34,
                "user_seconds": 5.67,
                "system_seconds": 1.89,
                "max_rss_bytes": 123456789,
            },
        )

    def test_parse_macos_time_rejects_missing_rss(self):
        with self.assertRaisesRegex(ValueError, "maximum resident set size"):
            bh.parse_macos_time("1.0 real 0.5 user 0.2 sys\n")


class QuastReportTests(unittest.TestCase):
    def test_read_quast_report_maps_metric_names_to_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "report.tsv"
            path.write_text(
                "Assembly\tfinal.contigs\n"
                "# contigs\t105\n"
                "N50\t110359\n"
                "Genome fraction (%)\t98.431\n"
            )
            self.assertEqual(
                bh.read_quast_report(path),
                {
                    "# contigs": "105",
                    "N50": "110359",
                    "Genome fraction (%)": "98.431",
                },
            )


class PreparationIntegrityTests(unittest.TestCase):
    def test_gunzip_repairs_modified_existing_target(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "reference.fna.gz"
            target = root / "reference.fna"
            with gzip.open(source, "wb") as handle:
                handle.write(b">ref\nACGT\n")
            target.write_text("modified")
            bh._gunzip(source, target)
            self.assertEqual(target.read_bytes(), b">ref\nACGT\n")

    def test_verify_run_set_requires_quast_reports(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "datasets.json"
            manifest.write_text(json.dumps({"ecoli": {}, "yeast": {}}))
            results = root / "results"
            for dataset in ("ecoli", "yeast"):
                for repetition in (1, 2, 3):
                    run = results / "case" / dataset / f"final-{repetition}"
                    run.mkdir(parents=True)
                    (run / "final.contigs.fa").write_text(">k1\nACGT\n")
            with (
                mock.patch.object(bh, "RESULTS_DIR", results),
                mock.patch.object(bh, "MANIFEST_PATH", manifest),
            ):
                with self.assertRaisesRegex(ValueError, "quast/report.tsv"):
                    bh.verify_run_set("case")

    def test_execution_provenance_rejects_file_mutations(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            def make_case():
                manifest_path = root / "manifest.json"
                manifest_path.write_text("{}")
                files = {}
                for name in (
                    "read1",
                    "read2",
                    "reference",
                    "reference_gz",
                    "binary",
                    "harness",
                ):
                    path = root / name
                    path.write_text(name)
                    files[name] = path
                input_provenance = {
                    "manifest_sha256": bh.sha256_file(manifest_path),
                    "datasets": {},
                }
                for dataset in ("ecoli", "yeast"):
                    input_provenance["datasets"][dataset] = {
                        "reads": {
                            "forward": bh.file_record(files["read1"]),
                            "reverse": bh.file_record(files["read2"]),
                        },
                        "reference": {
                            **bh.file_record(files["reference_gz"]),
                            "decompressed": bh.file_record(files["reference"]),
                        },
                    }
                run_root = root / "run"
                run_root.mkdir(exist_ok=True)
                (run_root / "build-provenance.json").write_text(
                    json.dumps(
                        {
                            "binaries": {
                                "megahit_core": bh.file_record(files["binary"])
                            },
                            "harness": {
                                "benchmark.py": bh.file_record(files["harness"])
                            },
                        }
                    )
                )
                return manifest_path, input_provenance, run_root, files

            manifest = {"ecoli": {}, "yeast": {}}
            manifest_path, provenance, run_root, _ = make_case()
            bh.validate_execution_provenance(
                run_root, manifest, provenance, manifest_path
            )
            for mutation in ("manifest", "reads", "reference", "binary"):
                with self.subTest(mutation=mutation):
                    manifest_path, provenance, run_root, files = make_case()
                    target = {
                        "manifest": manifest_path,
                        "reads": files["read1"],
                        "reference": files["reference"],
                        "binary": files["binary"],
                    }[mutation]
                    target.write_text("mutated")
                    with self.assertRaises(ValueError):
                        bh.validate_execution_provenance(
                            run_root, manifest, provenance, manifest_path
                        )

    def test_benchmark_environment_overrides_inherited_mercy_factor(self):
        with mock.patch.dict(
            os.environ, {"MEGAHIT_NUM_MERCY_FACTOR": "1.5"}, clear=False
        ):
            environment, fixed = bh.benchmark_environment(32)
        self.assertEqual(environment["MEGAHIT_NUM_MERCY_FACTOR"], "1.0")
        self.assertEqual(fixed["MEGAHIT_NUM_MERCY_FACTOR"], "1.0")
        self.assertEqual(environment["OMP_NUM_THREADS"], "32")


class ManifestTests(unittest.TestCase):
    def test_manifest_has_expected_accessions(self):
        manifest_path = Path(__file__).with_name("datasets.json")
        manifest = json.loads(manifest_path.read_text())
        self.assertEqual(manifest["ecoli"]["accession"], "ERR008613")
        self.assertEqual(manifest["yeast"]["accession"], "ERR1938683")
        self.assertEqual(manifest["yeast"]["expected"]["bases"], 995540100)


if __name__ == "__main__":
    unittest.main()
