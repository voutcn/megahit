import unittest

from benchmark.benchmark import ROOT


@unittest.skipUnless((ROOT / "release/CMakeCache.txt").exists(), "release build required")
class NativeBuildTests(unittest.TestCase):
    def test_m3_flag_is_effective_for_every_core_target(self):
        for target in (
            "megahit_core",
            "megahit_core_popcnt",
            "megahit_core_no_hw_accel",
        ):
            with self.subTest(target=target):
                flags = (
                    ROOT
                    / "release/CMakeFiles"
                    / f"{target}.dir/flags.make"
                ).read_text()
                self.assertIn("-mcpu=apple-m3", flags)


if __name__ == "__main__":
    unittest.main()
