#!/usr/bin/env python3
"""Check isolation of the new SM inputs and the original nine-amplitude controls."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import tempfile

from sewing_seeds import FOUR_POINT_INPUTS, LEGACY_FOUR_POINT_INPUTS, build, fingerprint


def read_legs(path):
    for line in path.read_text().splitlines():
        fields = [value.strip() for value in line.split("|")]
        if len(fields) >= 5 and fields[0] != "P1" and not fields[0].startswith("%"):
            yield tuple(value for value in fields[:-2] if value)


def omission_controls(restricted, root, binary):
    # Each test omits exactly one complete four-point input. Compare the
    # resulting five-point amplitude with the signed production catalog.
    data = (restricted / "amps2.mdl").read_bytes().splitlines(keepends=True)
    for quartet in LEGACY_FOUR_POINT_INPUTS:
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


def check_inputs(root, binary, omit, *, legacy=False, paired=False):
    with tempfile.TemporaryDirectory() as temp:
        restricted = Path(temp) / "seeds"
        build(root / "models", restricted, legacy=legacy, paired=paired)
        selection = LEGACY_FOUR_POINT_INPUTS if legacy else FOUR_POINT_INPUTS
        expected = {tuple(sorted(p)) for p in selection}
        primary = list(read_legs(restricted / "amps1.mdl"))
        elementary = not legacy and not paired
        if elementary:
            assert Counter(map(len, primary)) == {3: 71, 4: 1}
            assert not (restricted / "amps2.mdl").exists()
            assert [p for p in primary if len(p) != 3] == [("h",) * 4]
            # The entire recipe can run with no factorization catalog on disk.
            standalone = Path(temp) / "elementary"
            standalone.mkdir()
            for stem in ("amps", "vars", "func", "prtcls", "extlib"):
                name = f"{stem}1.mdl"
                (standalone / name).write_bytes((root / "models" / name).read_bytes())
            build(standalone, restricted)
        else:
            assert Counter(map(len, primary)) == {3: 71}
            full = list(read_legs(restricted / "amps2.mdl"))
            assert len(full) == len(expected) == (9 if legacy else 1)
            assert {tuple(sorted(p)) for p in full} == expected
        for number in ((1,) if elementary else (1, 2)):
            assert not any(line.lstrip().startswith(("SewingModel ", "Sewing4 "))
                           for line in (restricted / f"amps{number}.mdl").read_text().splitlines())
        manifest = json.loads((restricted / "sewing-inputs.json").read_text())
        assert manifest["schema"] == (1 if legacy else 2 if paired else 3)
        for filename, digest in manifest["files"].items():
            assert fingerprint((restricted / filename).read_bytes()) == digest
        for filename, entries in manifest["inputs"].items():
            original = (root / "models" / filename).read_bytes().splitlines(keepends=True)
            for row in entries:
                assert fingerprint(original[row["source_line"]-1]) == row["sha256"]
        build(root / "models", restricted, legacy=legacy, paired=paired)
        assert json.loads((restricted / "sewing-inputs.json").read_text()) == manifest
        try:
            build(root / "models", restricted, legacy=not legacy)
        except ValueError as error:
            assert "Existing contents differ" in str(error)
        else:
            raise AssertionError("Mixed different restricted models")
        if binary:
            subprocess.run([str(binary.resolve()), str(root), "--seed-models", str(restricted)], check=True)
            if legacy and omit:
                omission_controls(restricted, root, binary.resolve())


def check(root, binary=None, omit=False):
    check_inputs(root, binary, omit)
    check_inputs(root, binary, omit, paired=True)
    check_inputs(root, binary, omit, legacy=True)
    print("Verified the elementary model and both paired controls separately")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--binary", type=Path, help="run signed controls using test_four_point_sewing")
    parser.add_argument("--omit-each", action="store_true", help="test all nine single-input omissions")
    args = parser.parse_args()
    if args.omit_each and not args.binary:
        parser.error("--omit-each requires --binary")
    check(args.root.resolve(), args.binary, args.omit_each)
