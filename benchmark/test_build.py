import platform
import unittest
from unittest import mock

from benchmark.benchmark import ROOT


def apple_native_host():
    return platform.system() == "Darwin" and platform.machine() == "arm64"


@unittest.skipUnless((ROOT / "release/CMakeCache.txt").exists(), "release build required")
@unittest.skipUnless(apple_native_host(), "Apple Silicon host required")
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


class PlatformTests(unittest.TestCase):
    def test_linux_does_not_use_apple_m3_gate(self):
        with mock.patch.object(platform, "system", return_value="Linux"), mock.patch.object(
            platform, "machine", return_value="aarch64"
        ):
            self.assertFalse(apple_native_host())


if __name__ == "__main__":
    unittest.main()
