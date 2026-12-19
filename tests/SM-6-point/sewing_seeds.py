#!/usr/bin/env python3
"""Write restricted SM models for direct sewing.

The default uses only model 1, with the cubic interactions and the local
hhhh vertex. Use --paired to extract a complete hhhh amplitude from model
2 instead, or --legacy-nine to reproduce the original nine-amplitude fit.

    python3 tests/SM-6-point/sewing_seeds.py --models models --output tests/results/sm6-seeds
"""

import argparse
import errno
import hashlib
import json
import tempfile
from pathlib import Path

# Selection belongs to the SM experiment. Do not use any other four-point
# amplitude to determine the vector terms for the new construction.
FOUR_POINT_INPUTS = (("h", "h", "h", "h"),)
LEGACY_FOUR_POINT_INPUTS = (
    *FOUR_POINT_INPUTS,
    ("W+", "W-", "h", "h"),
    ("Z", "Z", "h", "h"),
    ("W+", "W-", "W+", "W-"),
    ("W+", "W-", "Z", "Z"),
    ("W+", "W-", "Z", "A.+"),
    ("W+", "W-", "Z", "A.-"),
    ("W+", "W-", "A.+", "A.-"),
    ("G.+", "G.+", "G.-", "G.-"),
)


def fingerprint(content):
    return hashlib.sha256(content).hexdigest()


def extract_rows(source, multiplicity, allowed):
    title = (b"SM elementary sewing inputs\n" if multiplicity is None else
             b"SM cubic sewing inputs\n" if multiplicity == 3 else b"SM complete four-point sewing inputs\n")
    output, selected, seen = [title], [], set()
    for n, raw in enumerate(source.read_bytes().splitlines(keepends=True), start=1):
        # No staged model should advertise a completion rule, flags or
        # higher-point tables from its parent directory.
        if n == 1 or raw.strip().startswith((b"VanishingTransverseBoundary ", b"AmplitudeParts ",
                                             b"SewingModel ", b"Sewing4 ")):
            continue
        fields = [value.strip() for value in raw.decode().split("|")]
        if len(fields) == 1 or fields[0] == "P1":
            output.append(raw)
            continue
        if fields[0].startswith("%"):
            continue
        if len(fields) < 5 or not all(fields[:3]) or not all(fields[-2:]):
            raise ValueError(f"{source.name} has an invalid amplitude on line {n}")
        legs = tuple(x for x in fields[:-2] if x)
        key = tuple(sorted(legs))
        if (multiplicity is not None and len(legs) != multiplicity) or (allowed is not None and key not in allowed):
            continue
        if allowed is not None and key in seen:
            raise ValueError(f"{source.name} has multiple rows for {legs}")
        if fields[-1].startswith("PendingConstructiveDerivation"):
            raise ValueError(f"{source.name} has an unfinished row for {legs}")
        seen.add(key)
        output.append(raw)
        selected.append(dict(legs=legs, source_line=n, sha256=fingerprint(raw)))
    if not selected or (allowed is not None and allowed != seen):
        raise ValueError(f"{source.name} does not supply every requested sewing input")
    return b"".join(output), selected


def build(models, output, *, paired=False, legacy=False):
    models, output = Path(models).resolve(), Path(output).resolve()
    if paired and legacy:
        raise ValueError("Choose just one restricted pair")
    selection = LEGACY_FOUR_POINT_INPUTS if legacy else FOUR_POINT_INPUTS
    required = {tuple(sorted(legs)) for legs in selection}
    files, rows = {}, {}
    tables = ((1, 3, None), (2, 4, required)) if paired or legacy else ((1, None, None),)
    for number, count, allowed in tables:
        name = f"amps{number}.mdl"
        files[name], rows[name] = extract_rows(models / name, count, allowed)
        for stem in ("vars", "func", "prtcls", "extlib"):
            name = f"{stem}{number}.mdl"
            files[name] = (models / name).read_bytes()
    elementary = [row["legs"] for row in rows["amps1.mdl"]]
    cubics = [tuple(sorted(p)) for p in elementary if len(p) == 3]
    noncubic = [p for p in elementary if len(p) != 3]
    expected_local = [] if paired or legacy else list(FOUR_POINT_INPUTS)
    if len(cubics) != 71 or len(set(cubics)) != 71 or noncubic != expected_local:
        raise ValueError("Expected 71 distinct SM cubics and only the requested scalar interaction")
    schema = 1 if legacy else 2 if paired else 3
    metadata = dict(schema=schema, inputs=rows, files={n: fingerprint(v) for n, v in files.items()})
    files["sewing-inputs.json"] = (json.dumps(metadata, indent=2) + "\n").encode()
    def verify_existing():
        if not output.is_dir() or {p.name for p in output.iterdir()} != set(files) or any(
                (output / name).is_symlink() or (output / name).read_bytes() != data for name, data in files.items()):
            raise ValueError(f"Use a new directory for the restricted models. Existing contents differ at {output}")
    if output.exists():
        verify_existing()
        return metadata
    output.parent.mkdir(parents=True, exist_ok=True)
    # Publish the complete input directory in one rename.
    with tempfile.TemporaryDirectory(prefix=".sewing-", dir=output.parent) as scratch:
        staged = Path(scratch) / "models"
        staged.mkdir()
        for name, data in files.items():
            (staged / name).write_bytes(data)
        try:
            staged.rename(output)
        except OSError as error:
            if error.errno not in (errno.EEXIST, errno.ENOTEMPTY):
                raise
            verify_existing()
    return metadata


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--models", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--paired", action="store_true", help="use the complete hhhh amplitude from model 2")
    group.add_argument("--legacy-nine", action="store_true", help="reproduce the original nine-amplitude fit")
    args = parser.parse_args()
    catalog = build(args.models, args.output, paired=args.paired, legacy=args.legacy_nine)
    for name, rows in catalog["inputs"].items():
        print(f"{name} contains {len(rows)} sewing input{'s' if len(rows) != 1 else ''}")
