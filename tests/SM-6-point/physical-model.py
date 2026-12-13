#!/usr/bin/env python3
"""Stage a fresh SM factorization model, never edit a live model in place.

Build hepcat-sm-physical-model in tests/SM-6-point. From the run directory:
  python3 src/tests/SM-6-point/physical-model.py --models src/models \
    --manifest five.tsv --points 5 --binary build/hepcat-sm-physical-model \
    --output staged-five --candidate

Use staged-five/models in the six-point residue checks. A candidate is private
and may precede validation. For a validated stage remove --candidate, supply
the completed manifest and choose a fresh output directory. Then run with
--models verified-five/models --points 6 --shared --part-bytes 48000000 and
the matching six-point manifest. The public model reader verifies every part.

The campaign supplies one TSV row per labeled helicity. Its columns are legs
(comma-separated), path (graph relative to the TSV or absolute), sha256 and,
for validated stages, native, madgraph and calchep (five points only). A PASS
is the campaign's final verdict after the full checks on that exact digest.
This tool checks coverage, hashes, poles, serialization and signed retrieval.
It does not turn screens into validation evidence or install any staged file.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from inventory import inventory, species

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from model_text import readable_expression


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def label(legs):
    # The five-point notebook and the tree enumeration can cross the same
    # family differently. Preserve the sequence within each vector species.
    names = legs.split(",")
    return (tuple(sorted(map(species, names))),
            tuple(p for p in names if species(p) == "A"),
            tuple(p for p in names if species(p) == "G"))


def records(models, manifest, points, candidate):
    expected = [label(row[3]) for row in inventory(models.parent, points)]
    required = ["native", "madgraph"] + (["calchep"] if points == 5 else [])
    graphs = {}
    with manifest.open(newline="") as src:
        for row in csv.DictReader(src, delimiter="\t"):
            key = label(row["legs"])
            if key in graphs:
                raise ValueError("Repeated assignment " + row["legs"])
            if not candidate and any(row.get(check) != "PASS" for check in required):
                raise ValueError("Incomplete validation for " + row["legs"])
            graph = (manifest.parent / row["path"]).resolve(strict=True)
            if any(c in str(graph) for c in "\t\r\n") or digest(graph) != row["sha256"]:
                raise ValueError("Invalid graph or hash for " + row["legs"])
            graphs[key] = row["legs"], graph, row["sha256"]
    if not graphs or graphs.keys() != set(expected) or len(expected) != len(graphs):
        raise ValueError(f"Expected the complete {points}-point inventory of {len(expected)} labels, "
                         f"got {len(graphs)} with {len(set(expected) - graphs.keys())} missing")
    return [graphs[key] for key in expected]


def write_table(models, staged, points, body, shared):
    masses = {}
    with (models / "prtcls2.mdl").open() as particles:
        for line in particles:
            fields = [s.strip() for s in line.split("|")]
            if len(fields) >= 7 and fields[4].isdigit():
                masses[fields[1]] = masses[fields[2]] = fields[5]
    count = 0
    with (models / "amps2.mdl").open(newline="") as old, staged.open("w", newline="") as dest:
        for line in old:
            if line.lstrip().startswith("AmplitudeParts "):
                raise ValueError("Stage from the unsplit lower-point table")
            if line.lstrip().startswith("===="):
                separator = line
                break
            if points == 6 and line.startswith("SM factorization:"):
                line = "SM factorization: complete four-, five- and six-point amplitudes\n"
            fields = [s.strip() for s in line.split("|")]
            if "|" in line and not fields[0].startswith("%"):
                size = len([s for s in fields[:-2] if s])
                if size > points:
                    raise ValueError("Refusing to invalidate a higher multiplicity in this table")
                if size == points:
                    continue
            dest.write(line)
        else:
            raise ValueError("Missing model terminator")
        dest.write(table_header(points))
        with body.open() as rows:
            for line in rows:
                fields = [s.strip() for s in line.split("|")]
                names = fields[:-2]
                text = fields[-1]
                if shared:
                    # Convert the leaves, retaining each arithmetic node once.
                    text = "Shared[" + ";".join(readable_expression(s, names, masses)
                                                 for s in text[7:-1].split(";")) + "]"
                else:
                    text = readable_expression(text, names, masses)
                dest.write(" | ".join(fields[:-1] + [text]) + "\n")
                count += 1
        dest.write(separator)
        shutil.copyfileobj(old, dest)
    return count


def table_header(points):
    return " | ".join(f"P{i+1}" for i in range(points)) + " | Factor | Amplitude/Factor\n"


def partition_table(table, points, expected, limit):
    """Split only the freshly written last block, preserving every row byte for byte."""
    header = table_header(points).encode()
    end = b"======\n"
    files = []
    count = 0
    part = None
    try:
        with table.open("rb") as source:
            for line in source:
                if line == header:
                    break
            else:
                raise ValueError("No new amplitude block")
            for line in source:
                if line.lstrip().startswith(b"===="):
                    break
                if len(header) + len(line) + len(end) > limit:
                    raise ValueError("A single amplitude exceeds the part size")
                if part is None or part.tell() + len(line) + len(end) > limit:
                    if part is not None:
                        part.write(end)
                        part.close()
                    path = table.with_name(f"{table.stem}.{points}.{len(files)+1}.mdl")
                    part = path.open("xb")
                    files.append(path)
                    part.write(header)
                part.write(line)
                count += 1
            else:
                raise ValueError("Missing terminator in the new block")
            if count != expected or not count or source.read().strip():
                raise ValueError("Incorrect row count or trailing data in staged table")
            part.write(end)
    finally:
        if part is not None:
            part.close()

    # Write the declaration before the first column header, then copy the lower
    # amplitudes unchanged. The caller works inside a private staging directory.
    primary = table.with_suffix(".tmp")
    with table.open("rb") as source, primary.open("xb") as output:
        title = source.readline()
        if not title or b"|" in title:
            raise ValueError("Expected the SM table title before the columns")
        output.write(title)
        output.write(f"AmplitudeParts {points} {len(files)} {count}\n".encode())
        for line in source:
            if line == header:
                break
            output.write(line)
        output.write(end)
    primary.replace(table)
    return files


def build(models, manifest, points, binary, output, candidate=False, shared=False, part_bytes=None):
    if output.exists() or models.name != "models":
        raise ValueError("Supply a models directory and a new output path")
    manifest_hash = digest(manifest)
    if points == 6:
        parent = json.loads((models.parent / "model-summary.json").read_text())
        if (parent["points"] != 5 or (parent["candidate"] and not candidate) or
                parent["sha256"] != digest(models / "amps2.mdl")):
            raise ValueError("The six-point stage needs the corresponding five-point model")
    entries = records(models, manifest, points, candidate)
    signatures = {tuple(sorted(legs.split(","))) for legs, _, _ in entries}
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as directory:
        work = Path(directory)
        staged = work / "models"
        staged.mkdir()
        for n in (1, 2):
            for stem in ("amps", "prtcls", "func", "vars", "extlib"):
                file = models / f"{stem}{n}.mdl"
                if file.name != "amps2.mdl":
                    shutil.copyfile(file, staged / file.name)
        graphs = work / "graphs.tsv"
        graphs.write_text("".join(f"{legs}\t{path}\n" for legs, path, _ in entries))
        body = work / "body.mdl"
        table = staged / "amps2.mdl"
        with (work / "retrieval.log").open("w") as log:
            subprocess.run([binary, "write", models, str(points), graphs, body], check=True, stdout=log)
            count = write_table(models, table, points, body, shared)
            body.unlink()
            parts = partition_table(table, points, count, part_bytes) if part_bytes is not None else []
            subprocess.run([binary, "verify", staged, str(points), graphs, body], check=True, stdout=log)
        if any(digest(path) != expected for _, path, expected in entries) or digest(manifest) != manifest_hash:
            raise ValueError("Campaign inputs changed during staging")
        shutil.copyfile(manifest, work / "manifest.tsv")
        summary = dict(points=points, candidate=candidate, labeled=len(entries), rows=count,
                       implicit_zeros=len(signatures) - count, shared=shared,
                       bytes=sum(p.stat().st_size for p in [table, *parts]),
                       parts={p.name: digest(p) for p in parts},
                       sha256=digest(table), parent_sha256=digest(models / "amps2.mdl"),
                       manifest_sha256=manifest_hash)
        (work / "model-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        work.rename(output)
    print("Private candidate" if candidate else "Verified stage", summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--models", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--points", type=int, choices=(5, 6), required=True)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--candidate", action="store_true", help="Private stage pending numerical checks")
    parser.add_argument("--shared", action="store_true", help="Keep the compact model graph for large rows")
    parser.add_argument("--part-bytes", type=int, help="Store new rows in parts of at most this many bytes")
    build(**vars(parser.parse_args()))
