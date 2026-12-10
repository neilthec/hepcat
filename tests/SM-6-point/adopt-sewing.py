#!/usr/bin/env python3
"""Give the existing six-point external campaign complete, signed sewing families.

The production worker can then reuse those amplitudes for its CalcHEP and
MadGraph checks. Existing validated amplitudes and external receipts take
precedence. Supply the frozen comparison checkout and the binary that made
the measurements, together with its labeled manifest and output directory.
"""
import argparse
import csv
import json
import shutil
import tempfile
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import campaign
from revision import model_hashes


def comparator():
    spec = spec_from_file_location("compare_sewing", Path(__file__).with_name("compare-sewing.py"))
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def adopt(work, sector, family, members, sources, signature, binary_sha, compare):
    if any(tuple(legs) not in sources for legs in members.values()):
        return "OUTSIDE_MANIFEST"
    signed = {}
    for h, legs in members.items():
        method_dir = sources[tuple(legs)]
        receipt = method_dir / "result.json"
        if not receipt.exists():
            return "AWAITING_SIGNED_FAMILY"
        row = compare.read_measurement(receipt)
        if row["inputs_sha256"] != signature:
            raise ValueError("Mismatched frozen inputs for " + str(receipt))
        if (row["status"] != "PASS" or row.get("final_method") != "sewing"
                or row["legs"].split(",") != legs or row["points"] != 100000):
            return "INCOMPLETE_SIGNED_FAMILY"
        seal = row.get("native_receipt_sha256") or compare.native_receipt_digest(method_dir / "native")
        signed[h] = (method_dir, row["seed"], seal, campaign.file_digest(receipt))

    folder = work / "sectors" / sector / family
    folder.mkdir(parents=True, exist_ok=True)
    with campaign.locked(folder / "lock"):
        if campaign.external_pass(folder, members):
            return "EXTERNAL_ALREADY_PASSED"
        native = folder / "native"
        native.mkdir(exist_ok=True)
        missing = [h for h, legs in members.items() if not campaign.native_pass(native / h, legs)]
        if not missing:
            return "NATIVE_ALREADY_PRESENT"
        archive = Path(tempfile.mkdtemp(prefix="signed-sewing-", dir=folder))
        for h in missing:
            method_dir, seed, seal, receipt_sha = signed[h]
            source = method_dir / "native"
            stage = archive / h
            stage.mkdir()
            for name in ("inputs.txt", "validation.txt", "construction.txt", "amplitude.expr", "status"):
                shutil.copyfile(source / name, stage / name)
            if not campaign.native_pass(stage, members[h], 100000, seed) or compare.native_receipt_digest(stage) != seal:
                raise ValueError("Incomplete signed receipt for " + str(source))
            campaign.dump(stage / "constructor.json", dict(
                method="sewing", source="signed comparison", inputs_sha256=signature,
                binary_sha256=binary_sha, result_sha256=receipt_sha, native_receipt_sha256=seal,
                amplitude_sha256=campaign.file_digest(stage / "amplitude.expr"), seed=seed))
        for h in missing:
            current = native / h
            if current.exists():
                current.rename(archive / ("previous-" + h))
            (archive / h).rename(current)
    return "ADOPTED"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "root", "binary", "manifest", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--sector", help="restrict to one production sector")
    p.add_argument("--family", help="restrict to one production family")
    p.add_argument("--external", action="store_true",
                   help="run production external validation of newly available complete families")
    a = p.parse_args()
    w = a.work.resolve()
    for name, expected in model_hashes(w).items():
        if campaign.file_digest(a.root / Path(name).relative_to("checkout")) != expected:
            raise ValueError("Comparison model differs from production: " + name)
    compare = comparator()
    signature = compare.input_signature(a.root, a.binary)
    binary_sha = campaign.file_digest(a.binary)
    with a.manifest.open(newline="") as f:
        sources = {}
        for r in csv.DictReader(f, delimiter="\t"):
            legs = tuple(r["legs"].split(","))
            if len(legs) == 6:
                if legs in sources:
                    raise ValueError("Repeated exact labels in the comparison manifest")
                sources[legs] = a.output / r["case"] / "sewing"
    cfg = campaign.read(w / "config.json")
    if a.external and not cfg["external"]:
        p.error("The production campaign must have an external validator")
    counts = Counter()
    for (sector, family), members in campaign.inventory(w / "manifest.tsv").items():
        if (a.sector and a.sector != sector) or (a.family and a.family != family):
            continue
        outcome = adopt(w, sector, family, members, sources, signature, binary_sha, compare)
        counts[outcome] += 1
        if outcome == "ADOPTED":
            print(sector, family, outcome, flush=True)
        if a.external and outcome in ("ADOPTED", "NATIVE_ALREADY_PRESENT"):
            plan = campaign.read(w / "state.json")["plan"]
            halt = campaign.halt_reason(w, plan)
            if halt:
                print(sector, family, "External replay deferred:", halt, flush=True)
                counts["EXTERNAL_DEFERRED"] += 1
                continue
            rc = campaign.family_worker(w, cfg, sector, family, plan)
            counts["EXTERNAL_INCOMPLETE" if rc else "EXTERNAL_PASS"] += 1
    print(json.dumps(counts, sort_keys=True))
    return int(bool(counts["EXTERNAL_INCOMPLETE"] or counts["EXTERNAL_DEFERRED"]))


if __name__ == "__main__":
    raise SystemExit(main())
