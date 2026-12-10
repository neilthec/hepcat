#!/usr/bin/env python3
"""Replay just one timed-out method with its original inputs and a separate budget.

Plan validation and construction timeouts separately. Each plan row records a
previous attempt's stage, phase-space seed, binary/model signature, and serial
timing. The new receipts live in a fresh directory and identify the retry's
worker count. A successful ordinary or sewing run is never selected.
"""
import argparse
import csv
from importlib import import_module
import json
from pathlib import Path
from types import SimpleNamespace

compare = import_module("compare-sewing")
FIELDS = ("ticket", "index", "case", "sector", "legs", "method", "stage",
          "seed", "points", "original_workers", "original_elapsed_s", "inputs_sha256")


def last_stage(folder, receipt):
    phase = receipt.get("failed_phase")
    if phase == "validation" or (not phase and (folder / "native" / "before-validation.txt").is_file()):
        return "validation"
    with (folder / "run.log").open() as log:
        stage = ""
        for line in log:
            if line.startswith("    ") and line.strip():
                stage = line.strip()
    return stage or "construction"


def plan(a):
    seen = set()
    for history in a.exclude_plan:
        with history.open(newline="") as f:
            seen.update((r["case"], r["method"]) for r in csv.DictReader(f, delimiter="\t"))
    wanted = set(a.index or [])
    with a.manifest.open(newline="") as src, a.tickets.open("x", newline="") as dest:
        out = csv.DictWriter(dest, FIELDS, delimiter="\t", lineterminator="\n")
        out.writeheader()
        ticket = 0
        for case in csv.DictReader(src, delimiter="\t"):
            if wanted and int(case["index"]) not in wanted:
                continue
            for method in ("ordinary", "sewing"):
                folder = a.previous / case["case"] / method
                receipt = folder / "result.json"
                if not receipt.exists() or (case["case"], method) in seen:
                    continue
                r = json.loads(receipt.read_text())
                if r["status"] != "TIMEOUT":
                    continue
                if r["method"] != method or any(str(r[k]) != case[k] for k in compare.MANIFEST_FIELDS):
                    raise ValueError("Timed-out receipt conflicts with manifest: " + str(receipt))
                stage = last_stage(folder, r)
                if (stage == "validation") != (a.phase == "validation"):
                    continue
                out.writerow(dict(case, ticket=ticket, method=method, stage=stage, seed=r["seed"],
                                  points=r["points"], original_workers=r["workers"],
                                  original_elapsed_s=r["elapsed_s"], inputs_sha256=r["inputs_sha256"]))
                ticket += 1
    print(ticket, a.phase, "retries selected")


def run(a):
    with a.tickets.open(newline="") as f:
        row = next((r for r in csv.DictReader(f, delimiter="\t") if int(r["ticket"]) == a.ticket), None)
    if row is None:
        raise ValueError("Ticket index is absent from plan")
    case = {k: row[k] for k in compare.MANIFEST_FIELDS}
    original = a.previous / row["case"] / row["method"] / "result.json"
    prior = json.loads(original.read_text())
    signature = compare.input_signature(a.root, a.binary)
    previous_signature = compare.input_signature(a.root, a.original_binary) if a.original_binary else signature
    if (prior["status"] != "TIMEOUT" or previous_signature != row["inputs_sha256"]
            or previous_signature != prior["inputs_sha256"] or prior["seed"] != int(row["seed"])
            or prior["points"] != int(row["points"]) or prior["method"] != row["method"]
            or prior["workers"] != int(row["original_workers"])
            or float(prior["elapsed_s"]) != float(row["original_elapsed_s"])
            or any(str(prior[k]) != case[k] for k in compare.MANIFEST_FIELDS)):
        raise ValueError("Previous timeout, frozen inputs, or phase-space seed changed")
    folder = a.output / row["case"] / row["method"]
    if (folder / "result.json").exists():
        existing = compare.read_measurement(folder / "result.json")
        if (existing["method"] != row["method"] or existing["inputs_sha256"] != signature
                or existing["seed"] != prior["seed"] or existing["points"] != prior["points"]
                or existing["workers"] != a.workers
                or any(str(existing[k]) != case[k] for k in compare.MANIFEST_FIELDS)):
            raise ValueError("Existing retry uses different settings")
        print(row["case"], row["method"], existing["status"], "(existing retry)")
        return int(existing["status"] != "PASS")
    # The frozen executable saves a formula after validation, so an interruption
    # during validation can require regenerating it. Its original measurement
    # remains in the source campaign.
    settings = SimpleNamespace(output=a.output, binary=a.binary, root=a.root,
                               seed=int(row["seed"]) - int(row["index"]),
                               points=int(row["points"]), workers=a.workers, timeout=a.timeout,
                               validation_timeout=None)
    passed = compare.run_method(settings, case, row["method"], signature)
    (folder / "retry.json").write_text(json.dumps(dict(row, timeout_seconds=a.timeout,
                                                        retry_workers=a.workers,
                                                        retry_inputs_sha256=signature), indent=2) + "\n")
    return int(not passed)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    cmds = p.add_subparsers(dest="cmd", required=True)
    make = cmds.add_parser("plan")
    make.add_argument("--manifest", type=Path, required=True)
    make.add_argument("--phase", choices=("validation", "construction"), required=True)
    make.add_argument("--exclude-plan", type=Path, action="append", default=[])
    make.add_argument("--index", type=int, action="append")
    retry = cmds.add_parser("run")
    for key in ("root", "binary", "output"):
        retry.add_argument("--" + key, type=Path, required=True)
    retry.add_argument("--ticket", type=int, required=True)
    retry.add_argument("--original-binary", type=Path,
                       help="Verify the original signature when retrying a revised executable with the same models")
    retry.add_argument("--workers", type=int, default=4)
    retry.add_argument("--timeout", type=int, default=6600)
    for cmd in (make, retry):
        for key in ("previous", "tickets"):
            cmd.add_argument("--" + key, type=Path, required=True)
    a = p.parse_args()
    if a.cmd == "plan":
        return plan(a)
    if a.workers < 1 or a.timeout < 1 or a.ticket < 0:
        p.error("Invalid budget or ticket")
    return run(a)


if __name__ == "__main__":
    raise SystemExit(main())
