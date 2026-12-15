#!/usr/bin/env python3
"""Stage the four- and five-point catalog selected by compact-model.cpp.

Recover CURRENT.mdl and PREVIOUS.mdl with git show REV:models/amps2.mdl
at the revisions below. Run compact-model with these tables in matching
model directories. Supply one TSV per shard, in any order. For example:

    python3 select-compact.py current.mdl previous.mdl staged.mdl 5-*.tsv

The TSVs contain signed test results, not the input formulas. Pin the two
files so a stale report cannot be applied to a different pair of catalogs.
"""
import argparse
import csv
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path


CURRENT = "a5295bb764c822b6e16179aaecefd3a0797c9e548107360b14e3088659c01fa9"   # 943e6e0
PREVIOUS = "654cc0cadbdad0a774c50aa4a10bbb6af3e224edb003e5b9b280a4e40fc36f11"  # e6e2dbe
FIELDS = ("legs previous_legs current_score previous_score current_leaves previous_leaves "
          "current_nonphysical previous_nonphysical seed compared decision detail").split()


def require(valid, message):
    if not valid:
        raise ValueError(message)


def catalog(path, expected_sha):
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == expected_sha, f"{path}: unexpected model SHA-256")
    lines = data.splitlines(keepends=True)
    index = {}
    signatures = set()
    counts = Counter()
    for i, line in enumerate(lines):
        if b"|" not in line or line.startswith(b"P1 "):
            continue
        labels = [p.strip().decode("ascii") for p in line.split(b"|")[:-2] if p.strip()]
        counts[len(labels)] += 1
        if len(labels) == 3:
            continue
        signature = tuple(sorted(labels))
        require(signature not in signatures, f"{path}: ambiguous row {signature}")
        signatures.add(signature)
        index[",".join(labels)] = i
    require(counts == {3: 71, 4: 357, 5: 1418}, f"{path}: unexpected multiplicities {counts}")
    return lines, index


def verify(row, ordinal, identical):
    """Replay the selector's physical-pole, complexity and signed-sampling gates."""
    key = row["legs"]
    require(row["previous_legs"] == key, f"{key}: differently ordered legs")
    require(row["seed"] == str(784100000 + ordinal * 8192), f"{key}: inconsistent seed")
    decision, detail = row["decision"], row["detail"]
    require(decision in ("previous", "current", "review") and detail, f"{key}: invalid decision")
    for name in FIELDS[2:10]:
        if name.endswith("_score") and not row[name]:
            continue  # expansion budget exceeded, compare leaf counts
        require(row[name].isascii() and row[name].isdigit(), f"{key}: malformed {name}")
    require(int(row["current_nonphysical"]) == 0, f"{key}: current model failed the pole audit")
    new, old = int(row["current_leaves"]), int(row["previous_leaves"])
    require(new > 0 and old > 0, f"{key}: missing leaf counts")
    scores = row["current_score"] and row["previous_score"]
    if scores:
        new = int(row["current_score"]), new
        old = int(row["previous_score"]), old
    if identical:
        require(new == old and row["previous_nonphysical"] == "0", f"{key}: inconsistent identical rows")

    compared = int(row["compared"])
    if int(row["previous_nonphysical"]) or old >= new:
        require(decision == "current" and compared == 0, f"{key}: ineligible earlier row")
    elif decision == "review":
        # Preserve the validated current row. Keep this case visible for follow-up.
        require(compared <= 64, f"{key}: invalid review count")
        print(f"Retained {key} for review after {compared} samples: {detail}", file=sys.stderr)
    else:
        reason = "Smaller by complexity then leaves" if scores else "Smaller by leaf count"
        require(decision == "previous" and compared == 64 and detail == reason,
                f"{key}: expected a signed 64-point pass for the simpler physical row")
    return decision


def select(current, previous, output, shards):
    lines, current_rows = catalog(current, CURRENT)
    old_lines, previous_rows = catalog(previous, PREVIOUS)
    require(current_rows.keys() == previous_rows.keys(), "Ordered row inventories differ")
    ordinal = {key: i for i, key in enumerate(current_rows)}
    seen = set()
    decisions = Counter()
    retained = Counter()
    for path in shards:
        with path.open(encoding="utf-8", newline="") as stream:
            table = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
            require(table.fieldnames == FIELDS, f"{path}: unexpected TSV header")
            for row in table:
                require(None not in row and None not in row.values(), f"{path}: malformed TSV record")
                key = row["legs"]
                require(key in ordinal and key not in seen, f"{path}: unexpected or repeated {key}")
                seen.add(key)
                i, earlier = current_rows[key], old_lines[previous_rows[key]]
                decision = verify(row, ordinal[key], lines[i] == earlier)
                decisions[decision] += 1
                if decision == "previous":
                    # Replace only this whole physical row. The preamble, sewing flags,
                    # cubic inputs, current ordering and line endings stay intact.
                    lines[i] = earlier
                elif decision == "current":
                    retained["nonphysical" if int(row["previous_nonphysical"]) else "no_improvement"] += 1
    require(seen == ordinal.keys(), f"Missing {len(ordinal) - len(seen)} decisions")
    staged = b"".join(lines)
    with output.open("xb") as dest:  # never overwrite either source or an existing staging file
        dest.write(staged)
    print(json.dumps(dict(rows=len(seen), decisions=decisions, retained=retained,
                          signed_points=64 * decisions["previous"],
                          sha256=hashlib.sha256(staged).hexdigest()), sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("current", "previous", "output"):
        parser.add_argument(name, type=Path, metavar=name.upper() + ".mdl")
    parser.add_argument("shards", type=Path, nargs="+", metavar="SHARD.tsv")
    try:
        select(**vars(parser.parse_args()))
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
