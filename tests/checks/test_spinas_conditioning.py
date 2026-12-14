"""Exercise the projection retry code with both supported SPINAS types."""

import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


class SpinSumConditioning(unittest.TestCase):
    def test_shared_projections(self):
        checks = Path(__file__).resolve().parent
        root = checks.parents[1]
        spinas = Path(os.environ.get("HEPCAT_SPINAS_DIRECTORY", root.parent / "spinas"))
        compiler = shutil.which(os.environ.get("CXX", "c++"))
        if not compiler or not (spinas / "include/spinas.h").is_file():
            self.skipTest("Set HEPCAT_SPINAS_DIRECTORY and install a C++17 compiler.")
        with tempfile.TemporaryDirectory() as output:
            binary = Path(output) / "retry"
            for precision in ("double", "long double"):
                with self.subTest(precision=precision):
                    flags = ["-DWITH_LONG_DOUBLE"] if precision == "long double" else []
                    subprocess.run([
                        compiler, "-std=c++17", "-O2", *flags,
                        "-I", str(root / "source/internal/export"),
                        "-I", str(spinas / "include"),
                        str(checks / "spinas-projection-retry-tests.cpp"), "-o", str(binary),
                    ], check=True)
                    subprocess.run([str(binary)], check=True)
