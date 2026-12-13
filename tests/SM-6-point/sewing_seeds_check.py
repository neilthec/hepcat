#!/usr/bin/env python3
"""Check model isolation and signed five- and six-point controls for the nine SM sewing inputs."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import tempfile

from sewing_seeds import FOUR_POINT_INPUTS, build, fingerprint


def read_legs(path):
    for line in path.read_text().splitlines():
        fields = [value.strip() for value in line.split("|")]
        if len(fields) >= 5 and fields[0] != "P1" and not fields[0].startswith("%"):
            yield tuple(value for value in fields[:-2] if value)


def omission_controls(restricted, root, binary):
    # Each test omits exactly one complete four-point input. Compare the
    # resulting five-point amplitude with the signed production catalog.
    data = (restricted / "amps2.mdl").read_bytes().splitlines(keepends=True)
    for quartet in FOUR_POINT_INPUTS:
        keep = []
        for raw in data:
            fields = [value.strip() for value in raw.decode().split("|")]
            if len(fields) < 5 or sorted(x for x in fields[:-2] if x) != sorted(quartet):
                keep.append(raw)
        assert len(keep) + 1 == len(data)
        (restricted / "amps2.mdl").write_bytes(b"".join(keep))
        witness = (*quartet, "G.+" if quartet[0]=="G.+" else "h")
        print(f"Omitted {','.join(quartet)}. Checking {','.join(witness)}.", flush=True)
        subprocess.run([str(binary), str(root), "--seed-models", str(restricted),
                        "--omission-control", *witness], check=True)
        six = (*witness, "G.-" if quartet[0]=="G.+" else "h")
        print(f"Checking {','.join(six)} with the same omission.", flush=True)
        subprocess.run([str(binary), str(root), "--seed-models", str(restricted),
                        "--omission-control", *six], check=True)


def check(root, binary=None, omit=False):
    with tempfile.TemporaryDirectory() as temp:
        restricted = Path(temp) / "seeds"
        build(root / "models", restricted)
        expected = {tuple(sorted(p)) for p in FOUR_POINT_INPUTS}
        cubics = list(read_legs(restricted / "amps1.mdl"))
        full = list(read_legs(restricted / "amps2.mdl"))
        assert Counter(map(len, cubics)) == {3: 71}
        assert len(full) == len(expected) == 9 and {tuple(sorted(p)) for p in full} == expected
        for number in (1, 2):
            assert not any(line.lstrip().startswith(("SewingModel ", "Sewing4 "))
                           for line in (restricted / f"amps{number}.mdl").read_text().splitlines())
        manifest = json.loads((restricted / "sewing-inputs.json").read_text())
        for filename, digest in manifest["files"].items():
            assert fingerprint((restricted / filename).read_bytes()) == digest
        for filename, entries in manifest["inputs"].items():
            original = (root / "models" / filename).read_bytes().splitlines(keepends=True)
            for row in entries:
                assert fingerprint(original[row["source_line"]-1]) == row["sha256"]
        build(root / "models", restricted)
        if binary:
            subprocess.run([str(binary.resolve()), str(root), "--seed-models", str(restricted)], check=True)
            if omit:
                omission_controls(restricted, root, binary.resolve())
    print("Verified 71 cubic inputs and nine complete four-point amplitudes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--binary", type=Path, help="run signed controls using test_four_point_sewing")
    parser.add_argument("--omit-each", action="store_true", help="test all nine single-input omissions")
    args = parser.parse_args()
    if args.omit_each and not args.binary:
        parser.error("--omit-each requires --binary")
    check(args.root.resolve(), args.binary, args.omit_each)
