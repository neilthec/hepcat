"""Regenerate the SM inventory before auditing the published regression inputs.

This is a coverage test. It deliberately cannot certify numerical agreement.
It runs without a previous calculation, reference-generator installation or
saved result directory.
"""
import argparse
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent


def require_evidence(folder):
    """A partial calculation must not silently replace a finished family."""
    examples = {}
    for name in ("two-point.tsv", "three-point.tsv", "four-point.tsv"):
        with (folder / name).open(encoding="utf-8", newline="") as source:
            for row in csv.DictReader(source, delimiter="\t"):
                if row["role"] == "one-adjoint":
                    continue
                family = row["family"]
                for key in row["sample_selector"].split():
                    if key in examples:
                        raise ValueError(f"Same formula {key} for {family} and {examples[key]}")
                    examples[key] = family
                refs = (("independent_evidence",) if name == "two-point.tsv"
                        else ("feynman", "madloop"))
                for key in ("sample_selector", "symbolic_source", "numerical_source",
                            "spinas", "direct_checks", *refs):
                    if row[key].strip() in ("", "-"):
                        raise ValueError(f"{name} lacks {key} for {row['family']}")
                if name == "four-point.tsv":
                    if row["external_scope"] not in {
                            "model-loop", "model-EW", "model-QCD", "model-QCD+EW"}:
                        raise ValueError(f"Partial model comparison for {row['family']}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("generator", type=Path)
    parser.add_argument("models", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="sm-loop-inventory-") as directory:
        subprocess.run([args.generator.resolve(), args.models.resolve(), directory],
                       check=True)
        for script in ("verify.py", "audit-two.py", "audit-three.py", "audit-four.py"):
            subprocess.run([sys.executable, "-B", HERE / script, directory], check=True)
    # Check every nonzero decay helicity on its own scale. A Born
    # interference cannot supply this cross-check on a forbidden slot.
    subprocess.run([sys.executable, "-B",
                    HERE.parent / "checks/charged-decay-madloop/audit-spins.py"], check=True)
    require_evidence(HERE)
    print("Coverage checked. Run the amplitude tests separately for numerical agreement.")


if __name__ == "__main__":
    main()
