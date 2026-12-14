"""Compare the generated tensor programs with explicit spin symmetrization."""

import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


class SpinTensorTiles(unittest.TestCase):
    def test_bounded_projections(self):
        checks = Path(__file__).resolve().parent
        compiler = shutil.which(os.environ.get("CXX", "c++"))
        if not compiler:
            self.skipTest("A C++17 compiler is needed for the generated spin sums.")
        with tempfile.TemporaryDirectory() as tmp:
            generate = Path(tmp) / "generate"
            source = Path(tmp) / "spin-sums.cpp"
            test = Path(tmp) / "compare"
            subprocess.run([
                compiler, "-std=c++17", "-I", str(checks.parents[1] / "csource"),
                str(checks / "spinas-tensor-tiles.cpp"), "-o", str(generate),
            ], check=True)
            with source.open("w") as output:
                subprocess.run([str(generate)], stdout=output, check=True)
            subprocess.run([compiler, "-std=c++17", str(source), "-o", str(test)], check=True)
            subprocess.run([str(test)], check=True)
