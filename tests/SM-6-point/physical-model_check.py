#!/usr/bin/env python3
"""Run with --build DIR containing hepcat-sm-physical-sewing and hepcat-sm-physical-model."""

import argparse
from pathlib import Path
import runpy
import subprocess
import tempfile

import sewing_seeds


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
stage = runpy.run_path(str(HERE / "physical-model.py"))


def reject_manifest(path, candidate, message):
    try:
        stage["records"](ROOT / "models", path, 5, candidate)
    except ValueError as error:
        if message in str(error):
            return
        raise
    raise AssertionError(f"Accepted invalid input, expected {message}")


def check(build, work):
    seed_dir = work / "seeds"
    sewing_seeds.build(ROOT / "models", seed_dir)
    # Test publication from the lower table even when the checkout already
    # supplies its six-point rows in separate parts.
    lower = work / "lower"
    lower.mkdir()
    (lower / "prtcls2.mdl").write_bytes((ROOT / "models/prtcls2.mdl").read_bytes())
    with (ROOT / "models/amps2.mdl").open("rb") as src, (lower / "amps2.mdl").open("wb") as dest:
        for line in src:
            if not line.lstrip().startswith(b"AmplitudeParts "):
                dest.write(line)
    writer = build / "hepcat-sm-physical-model"
    sewing = build / "hepcat-sm-physical-sewing"
    cases = {
        5: ["G.+,G.+,G.+,G.+,G.+", "G.+,G.+,G.+,G.-,G.-", "G.+,G.-,G.+,G.-,G.+",
            "d,D,d,D,h", "W+,W-,h,h,h"],
        6: ["h,h,h,h,h,h", "d,D,d,D,t,T"],
    }
    for points, rows in cases.items():
        graphs = work / "graphs.tsv"
        manifest = work / "manifest.tsv"
        with graphs.open("w") as records, manifest.open("w") as tsv:
            tsv.write("legs\tpath\tsha256\n")
            for i, legs in enumerate(rows):
                output = work / f"case-{points}-{i}"
                subprocess.run([sewing, ROOT, output, "100000", "839841", "1", "--method", "direct",
                                "--seeds", seed_dir, "--freeze-only", *legs.split(",")],
                               stdout=subprocess.DEVNULL, check=True)
                graph = output / "amplitude.expr"
                records.write(f"{legs}\t{graph}\n")
                tsv.write(f"{legs}\t{graph}\t{stage['digest'](graph)}\n")
        if points == 5:
            reject_manifest(manifest, False, "Incomplete validation")
            reject_manifest(manifest, True, "complete 5-point inventory")
            manifest.write_text(manifest.read_text().rstrip()[:-1] + "X\n")
            reject_manifest(manifest, True, "Invalid graph")

        body = work / "body.mdl"
        args = [str(points), graphs, body]
        subprocess.run([writer, "write", ROOT / "models", *args], check=True)
        table = work / "amps2.mdl"
        for name in ("vars", "prtcls", "func", "extlib"):
            file = work / (name + "2.mdl")
            if not file.exists():
                file.write_bytes((ROOT / "models" / file.name).read_bytes())
        for shared in (False, True):
            count = stage["write_table"](lower, table, points, body, shared)
            if count != (3 if points == 5 else 2):
                raise AssertionError("Failed to omit the zero and consolidate helicity permutations")
            subprocess.run([writer, "verify", work, *args], check=True)
        original = table.read_bytes()
        header = stage["table_header"](points).encode()
        rows = original.split(header, 1)[1].splitlines(keepends=True)[:count]
        limit = len(header) + max(map(len, rows)) + len(b"======\n")
        files = stage["partition_table"](table, points, count, limit)
        if len(files) < 2 or any(f.stat().st_size > limit for f in files):
            raise AssertionError("Failed to respect the requested part size")
        subprocess.run([writer, "verify", work, *args], check=True)
        files[-1].unlink()
        if not subprocess.run([writer, "verify", work, *args], stderr=subprocess.PIPE).returncode:
            raise AssertionError("A missing part must not be interpreted as implicit zeros")
        table.write_bytes(original)
        # Changing just the overall sign must invalidate the round trip even
        # though every polarization-summed squared amplitude would agree.
        table.write_text(table.read_text().replace(" | 1 | Shared[", " | -1 | Shared[", 1))
        result = subprocess.run([writer, "verify", work, *args], stderr=subprocess.PIPE, text=True)
        if not result.returncode or "differs from original graph" not in result.stderr:
            raise AssertionError("Failed to detect changed amplitude sign")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temporary:
        check(args.build.resolve(), Path(temporary))
