import gzip
import hashlib
import io
import json
import subprocess
import tarfile
import tempfile
import unittest
from pathlib import Path

from benchmark import benchmark as bh
from benchmark import prepare_extended as pe


def fastq_records(records):
    return "".join(
        f"@{name}\n{sequence}\n+\n{'I' * len(sequence)}\n"
        for name, sequence in records
    ).encode()


def write_archive(path, members):
    with tarfile.open(path, "w:gz") as archive:
        for name, payload in members:
            if isinstance(payload, bytes):
                member = tarfile.TarInfo(name)
                member.size = len(payload)
                archive.addfile(member, io.BytesIO(payload))
            else:
                member = tarfile.TarInfo(name)
                member.type = tarfile.DIRTYPE
                archive.addfile(member)


class ArchiveSelectionTests(unittest.TestCase):
    def test_selected_pair_among_multiple_libraries_and_default_compatibility(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive = root / "multi.tgz"
            write_archive(
                archive,
                [
                    ("lane-a/frag_1.fastq.gz", b"lane-a-first"),
                    ("lane-a/frag_2.fastq.gz", b"lane-a-second"),
                    ("lane-b/frag_1.fastq.gz", b"lane-b-first"),
                    ("lane-b/frag_2.fastq.gz", b"lane-b-second"),
                ],
            )
            first, second = bh.extract_fastq_pair(
                archive,
                root / "selected",
                "sample",
                member_names=(
                    "lane-b/frag_1.fastq.gz",
                    "lane-b/frag_2.fastq.gz",
                ),
            )
            self.assertEqual(first.read_bytes(), b"lane-b-first")
            self.assertEqual(second.read_bytes(), b"lane-b-second")
            with self.assertRaisesRegex(ValueError, "exactly two FASTQ"):
                bh.extract_fastq_pair(archive, root / "default-multi", "sample")

            default_archive = root / "default.tgz"
            write_archive(
                default_archive,
                [
                    ("frag_1.fastq.gz", b"first"),
                    ("frag_2.fastq.gz", b"second"),
                ],
            )
            first, second = bh.extract_fastq_pair(
                default_archive, root / "default", "sample"
            )
            self.assertEqual((first.read_bytes(), second.read_bytes()), (b"first", b"second"))

    def test_unsafe_duplicate_missing_and_nonregular_members_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            selected = ("lane/frag_1.fastq.gz", "lane/frag_2.fastq.gz")
            cases = [
                [
                    ("../frag_1.fastq.gz", b"unsafe"),
                    ("lane/frag_2.fastq.gz", b"second"),
                ],
                [
                    (selected[0], b"first-a"),
                    (selected[0], b"first-b"),
                    (selected[1], b"second"),
                ],
                [(selected[0], b"first")],
                [
                    (selected[0], None),
                    (selected[1], b"second"),
                ],
            ]
            for index, members in enumerate(cases):
                with self.subTest(index=index):
                    archive = root / f"bad-{index}.tgz"
                    write_archive(archive, members)
                    with self.assertRaises(ValueError):
                        bh.extract_fastq_pair(
                            archive,
                            root / f"out-{index}",
                            "sample",
                            member_names=selected,
                        )

    def test_wrong_mates_and_extensions_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive = root / "wrong.tgz"
            write_archive(
                archive,
                [
                    ("lane/frag_1.fastq.gz", b"first"),
                    ("lane/frag_2.fq", b"second"),
                ],
            )
            with self.assertRaisesRegex(ValueError, "matching"):
                bh.extract_fastq_pair(
                    archive,
                    root / "out",
                    "sample",
                    member_names=("lane/frag_1.fastq.gz", "lane/frag_2.fq"),
                )

            wrong_mates = root / "wrong-mates.tgz"
            write_archive(
                wrong_mates,
                [
                    ("lane-a/frag_1.fastq.gz", b"first"),
                    ("lane-b/frag_1.fastq.gz", b"also-first"),
                ],
            )
            with self.assertRaisesRegex(ValueError, "matching"):
                bh.extract_fastq_pair(
                    wrong_mates,
                    root / "out-mates",
                    "sample",
                    member_names=(
                        "lane-a/frag_1.fastq.gz",
                        "lane-b/frag_1.fastq.gz",
                    ),
                )


class PreparationTests(unittest.TestCase):
    def _fixture(self, root, malformed=False):
        first = fastq_records(
            [("pair1/1", "ACGT"), ("pair2/1", "AC")]
        )
        second = fastq_records([("pair1/2", "TGCA"), ("pair2/2", "G")])
        if malformed:
            first = b"@pair1/1\nACGT\n+\nIII\n"
        first_gz = gzip.compress(first, mtime=0)
        second_gz = gzip.compress(second, mtime=0)
        reference = gzip.compress(b">ref\nACGTACGT\n", mtime=0)
        archive = root / "source.tgz"
        write_archive(
            archive,
            [
                ("library/frag_1.fastq.gz", first_gz),
                ("library/frag_2.fastq.gz", second_gz),
            ],
        )
        reference_gz = root / "reference.fna.gz"
        reference_gz.write_bytes(reference)
        manifest = {
            "sample": {
                "accession": "sample",
                "k_list": "21,29,39,59,79,99,119",
                "archive": {
                    "url": archive.as_uri(),
                    "filename": "sample.tgz",
                    "bytes": archive.stat().st_size,
                    "md5": hashlib.md5(archive.read_bytes()).hexdigest(),
                    "members": [
                        "library/frag_1.fastq.gz",
                        "library/frag_2.fastq.gz",
                    ],
                },
                "expected": {
                    "pairs": 2,
                    "bases": 11,
                    "forward_sha256": hashlib.sha256(first_gz).hexdigest(),
                    "reverse_sha256": hashlib.sha256(second_gz).hexdigest(),
                },
                "reference": {
                    "accession": "GCF_TEST",
                    "url": reference_gz.as_uri(),
                    "filename": "reference.fna.gz",
                    "bytes": reference_gz.stat().st_size,
                    "md5": hashlib.md5(reference).hexdigest(),
                    "md5_source": reference_gz.as_uri() + "#md5checksums.txt",
                },
            }
        }
        path = root / "extended.json"
        path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        return path

    def test_prepare_validates_and_repeats_with_stable_provenance(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = self._fixture(root)
            data_dir = root / "data"
            first = pe.prepare_extended(manifest, data_dir)
            second = pe.prepare_extended(manifest, data_dir)
            self.assertEqual(first, second)
            reads = first["datasets"]["sample"]["reads"]
            self.assertEqual(reads["pairs"], 2)
            self.assertEqual(reads["bases"], 11)
            self.assertEqual(reads["read_count"], 4)
            self.assertEqual(reads["min_read_length"], 1)
            self.assertEqual(reads["max_read_length"], 4)
            self.assertEqual(reads["read_lengths"]["forward"], {"4": 1, "2": 1})
            self.assertEqual(reads["read_lengths"]["reverse"], {"4": 1, "1": 1})
            dataset = first["datasets"]["sample"]
            expected_archive = json.loads(manifest.read_text())["sample"]["archive"]
            self.assertEqual(dataset["archive"]["bytes"], expected_archive["bytes"])
            self.assertEqual(dataset["archive"]["md5"], expected_archive["md5"])
            self.assertIn("sha256", dataset["archive"])
            self.assertEqual(dataset["reference"]["stats"]["bases"], 8)
            self.assertEqual(dataset["reference"]["stats"]["sequences"], 1)
            self.assertEqual(dataset["reference"]["decompressed"]["bytes"], 14)
            self.assertIn("md5", dataset["reference"])
            self.assertIn("md5_source", dataset["reference"])
            self.assertIn("manifest_sha256", first)
            self.assertFalse((data_dir / "sample/sample_1.fastq.gz").read_bytes().startswith(b">ref"))
            self.assertNotIn(">ref\nACGTACGT", json.dumps(first))

    def test_corrupt_existing_archive_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = self._fixture(root)
            data_dir = root / "data"
            pe.prepare_extended(manifest, data_dir)
            archive = data_dir / "sample/sample.tgz"
            archive.write_bytes(b"corrupt")
            with self.assertRaisesRegex(ValueError, "wrong byte count|wrong MD5"):
                pe.prepare_extended(manifest, data_dir)

    def test_malformed_pair_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = self._fixture(root, malformed=True)
            with self.assertRaisesRegex(ValueError, "truncated FASTQ"):
                pe.prepare_extended(manifest, root / "data")

    def test_reference_decompression_repairs_modified_existing_target(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = self._fixture(root)
            data_dir = root / "data"
            pe.prepare_extended(manifest, data_dir)
            target = data_dir / "references/reference.fna"
            target.write_text("modified")
            pe.prepare_extended(manifest, data_dir)
            self.assertEqual(target.read_bytes(), b">ref\nACGTACGT\n")

    def test_extended_manifest_pins_measured_counts_and_official_checksums(self):
        manifest = json.loads(pe.EXTENDED_MANIFEST_PATH.read_text())
        self.assertEqual(
            manifest["staph_aureus"]["expected"],
            {
                "pairs": 647052,
                "bases": 130704504,
                "forward_sha256": "5b051e9eb8ee0fbdb5ce267341e4b303518a243d13cc790ac21f01033c3336da",
                "reverse_sha256": "bdcfd1ba7b6c44ef766060f78fd4a20fb1d8038e62b2958e39799e3747c028a4",
            },
        )
        self.assertEqual(
            manifest["rhodo_sphaeroides"]["expected"],
            {
                "pairs": 1025434,
                "bases": 207137668,
                "forward_sha256": "105fcbd8af0365e7b29ce5dbcfcae93ac850b55875fc864c9dcc5af565a2d6a0",
                "reverse_sha256": "6973fa1e2604a673b8b32e569e6a9f00c5c79b8f5d7f775a4af4ef0c6445a22d",
            },
        )
        self.assertEqual(
            manifest["staph_aureus"]["reference"]["md5"],
            "991e077585099f2f357e6256f242f085",
        )
        self.assertEqual(
            manifest["rhodo_sphaeroides"]["reference"]["md5"],
            "56c224ca6c1d094444ef5582233523bc",
        )
        for dataset in manifest.values():
            self.assertEqual(dataset["k_list"], "21,29,39,59,79,99,119")
            self.assertNotIn("sequence", dataset)

    def test_original_manifest_unchanged_and_generated_data_ignored(self):
        root = Path(__file__).resolve().parent.parent
        original = subprocess.check_output(
            ["git", "show", "HEAD:benchmark/datasets.json"], cwd=root
        )
        self.assertEqual(original, (root / "benchmark/datasets.json").read_bytes())
        for path in (
            "benchmark/data/extended_provenance.json",
            "benchmark/data/staph_aureus/reads.fastq.gz",
            "benchmark/data/references/reference.fna",
        ):
            subprocess.run(["git", "check-ignore", "-q", path], cwd=root, check=True)


if __name__ == "__main__":
    unittest.main()
