"""Use the native independent Dirac recursion verbatim with a GMP-backed scalar type."""
import sys
from pathlib import Path

source = Path(sys.argv[1]).read_text()
substitutions = [
    ('"validation_numeric.hpp"', '"wide-dirac-adapter.hpp"'),
    ("namespace hepcat::validation::dirac_current", "namespace wide_dirac"),
    ("std::sqrt(2.L)", "real(sqrt(real(2)))"),
    ("std::pow(e, n - 2)", "power_int(e,n-2)"),
    ("/ (invariant[s] - m * m)", "/ real(invariant[s] - m * m)"),
]
for original, replacement in substitutions:
    if original not in source:
        raise ValueError(f"Unrecognized Dirac-current implementation. Missing {original!r}")
    source = source.replace(original, replacement)
Path(sys.argv[2]).write_text(source)
