import re
import subprocess
import tempfile
import unittest
from pathlib import Path

from benchmark.benchmark import ROOT


@unittest.skipUnless((ROOT / "release/megahit").exists(), "native release build required")
class MultithreadedDeterminismTests(unittest.TestCase):
    def test_toy_assembly_is_byte_identical_between_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            outputs = []
            for name in ("run-1", "run-2"):
                output = Path(tmp) / name
                subprocess.run(
                    [
                        str(ROOT / "release/megahit"),
                        "--test",
                        "--keep-tmp-files",
                        "-t",
                        "32",
                        "-o",
                        str(output),
                    ],
                    cwd=ROOT,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                    check=True,
                )
                outputs.append((output / "final.contigs.fa").read_bytes())
            self.assertEqual(outputs[0].count(b">k"), 2)
            self.assertEqual(outputs[0], outputs[1])

    def test_length_filter_does_not_emit_short_intermediate_contigs(self):
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "run"
            subprocess.run(
                [
                    str(ROOT / "release/megahit"),
                    "--test",
                    "--keep-tmp-files",
                    "--no-local",
                    "--min-contig-len",
                    "1000",
                    "-t",
                    "32",
                    "-o",
                    str(output),
                ],
                cwd=ROOT,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                check=True,
            )
            intermediate = output / "intermediate_contigs"
            short_standalone = []
            for path in intermediate.glob("*.contigs.fa"):
                for header in path.read_text().splitlines():
                    if not header.startswith(">"):
                        continue
                    length = int(re.search(r"\blen=(\d+)$", header).group(1))
                    if "flag=0" not in header and length < 1000:
                        short_standalone.append((path.name, header))
            self.assertEqual(short_standalone, [])


if __name__ == "__main__":
    unittest.main()
