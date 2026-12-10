#!/usr/bin/env python3
"""Compare the latest complete ordinary/sewing pair for each labeled inventory case."""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

METHODS = ("ordinary", "sewing")


def records(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def indexed(path):
    index = {}
    for row in records(path):
        key = row["case"], row["method"]
        if key in index or row["method"] not in METHODS:
            raise ValueError(f"Duplicate or unknown method at {key} in {path}")
        index[key] = row
    return index


def write(path, fields, rows):
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def signed(row):
    if "signed_row" in row:
        fields = row["signed_row"].split()
        if len(fields) < 7:
            return dict(signed_status="", compared="", mismatches="", max_rel="", first_failing_seed="")
        if fields[0] != "Feynman":
            raise ValueError("Unrecognized signed benchmark data")
        return dict(signed_status=fields[1], compared=fields[2], mismatches=fields[4], max_rel=fields[6],
                    first_failing_seed=fields[11] if len(fields)>11 and fields[11].isdigit() else "")
    mismatches = row.get("mismatches", "")
    compared = row.get("compared", "")
    sign = "FAIL" if mismatches and int(mismatches) else ("PASS" if compared and int(compared) > 0 else "")
    return dict(signed_status=sign, compared=row.get("compared", ""), mismatches=mismatches,
                max_rel=row.get("max_rel", ""), first_failing_seed=row.get("first_failing_seed", ""))


def paired(case, snapshot, measurements, signed_rows):
    out = dict(index=case["index"], case=case["case"], sector=case["sector"], legs=case["legs"],
               snapshot=snapshot)
    for method in METHODS:
        k = case["case"], method
        m, s = measurements[k], signed_rows[k]
        if m["legs"] != case["legs"] or m["sector"] != case["sector"] or s["legs"] != case["legs"]:
            raise ValueError(f"Inventory disagreement for {k} in {snapshot}")
        if m["index"] != case["index"] or (s.get("inputs_sha256") and s["inputs_sha256"] != m["inputs_sha256"]) or (
                s.get("seed") and s["seed"] != m["seed"]):
            raise ValueError(f"Different measurement and validation inputs for {k} in {snapshot}")
        for field in ("points", "seed", "host", "workers", "inputs_sha256"):
            if not m[field] or (method == "sewing" and m[field] != out[field]):
                raise ValueError(f"Unmatched {field} for {k} in {snapshot}")
            out[field] = m[field]
        checks = signed(s)
        if m["status"] == "PASS" and (s["status"] != "PASS" or m["final_method"] != method or
                checks["signed_status"] != "PASS" or checks["compared"] != m["points"] or int(checks["mismatches"]) != 0):
            raise ValueError(f"Passing row lacks matching signed evidence for {k} in {snapshot}")
        fields = ("status", "complexity", "construction_s", "construction_peak_bytes")
        out.update({f"{method}_{f}": m.get(f, "") for f in fields})
        out.update({f"{method}_{f}": value for f, value in checks.items()})
        for f in ("nonzero", "max_abs", "receipt_sha256"):
            out[f"{method}_{f}"] = s.get(f, "")
    out["sewing_route"] = measurements[case["case"], "sewing"].get("sewing_route", "")
    passed = all(out[m+"_status"] == "PASS" for m in METHODS)
    out["construction_speedup"] = ""
    out["peak_memory_ratio"] = ""
    if passed:
        for output, numerator, denominator, metric in (
            ("construction_speedup", "ordinary", "sewing", "construction_s"),
            ("peak_memory_ratio", "sewing", "ordinary", "construction_peak_bytes"),
        ):
            top, bottom = out[numerator+"_"+metric], out[denominator+"_"+metric]
            if top and bottom and float(top) > 0 and float(bottom) > 0:
                out[output] = float(top)/float(bottom)
    return out


def percentile(values, p):
    values = sorted(values)
    if not values:
        return ""
    location = p*(len(values)-1)
    lo = math.floor(location)
    frac = location-lo
    return format(values[lo] + frac*(values[math.ceil(location)]-values[lo]), ".8g")


def sector_summary(sector, rows):
    result = {"sector": sector, "cases": len(rows), "both_pass": sum(r["ordinary_status"] == r["sewing_status"] == "PASS" for r in rows)}
    for method in METHODS:
        statuses = [r[method+"_status"] for r in rows]
        for label, state in (("pass","PASS"),("validation_fail","VALIDATION_FAIL"),
                             ("validation_unresolved","VALIDATION_UNRESOLVED"),
                             ("construction_unresolved","CONSTRUCTION_UNRESOLVED"),("timeout","TIMEOUT")):
            result[method+"_"+label] = statuses.count(state)
        result[method+"_other"] = len(rows) - sum(result[method+"_"+x] for x in
            ("pass","validation_fail","validation_unresolved","construction_unresolved","timeout"))
        result[method+"_signed_mismatch"] = sum(r[method+"_signed_status"] == "FAIL" for r in rows)
    valid = [r for r in rows if r["ordinary_status"] == r["sewing_status"] == "PASS"]
    result["sewing_faster"] = sum(r["construction_speedup"] > 1 for r in valid if r["construction_speedup"] != "")
    scores = [(int(r["ordinary_complexity"]), int(r["sewing_complexity"])) for r in valid
              if r["ordinary_complexity"] != "" and r["sewing_complexity"] != ""]
    result["sewing_simpler"] = sum(sewing < ordinary for ordinary, sewing in scores)
    result["equal_complexity"] = sum(sewing == ordinary for ordinary, sewing in scores)
    result["sewing_more_complex"] = sum(sewing > ordinary for ordinary, sewing in scores)
    for metric in ("construction_speedup", "peak_memory_ratio"):
        available = [r[metric] for r in rows if r[metric] != ""]
        result[metric+"_pairs"] = len(available)
        for k in (10, 50, 90):
            result[f"{metric}_p{k}"] = percentile(available, k/100)
    return result


def write_sectors(output, rows):
    by_sector = defaultdict(list)
    for row in rows:
        by_sector[row["sector"]].append(row)
    summaries = [sector_summary("All sectors", rows)]
    summaries.extend(sector_summary(s,group) for s,group in by_sector.items())
    write(output/"sectors.tsv", summaries[0].keys(), summaries)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--manifest", type=Path)
    inputs.add_argument("--from-cases", type=Path, help="rebuild sector percentiles from an archived cases.tsv")
    p.add_argument("--batch", nargs=3, action="append", metavar=("SNAPSHOT","MEASUREMENTS","SIGNED"),
                   help="repeat in chronological order; each row is used only with its partner from the same snapshot")
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    if a.from_cases:
        if a.batch:
            p.error("--from-cases reads the selected pairs directly")
        rows = records(a.from_cases)
        for r in rows:
            for field in ("construction_speedup", "peak_memory_ratio"):
                if r[field]:
                    r[field] = float(r[field])
        a.output.mkdir(parents=True, exist_ok=True)
        write_sectors(a.output, rows)
        return
    if not a.batch:
        p.error("--manifest requires at least one --batch")
    manifest = records(a.manifest)
    cases = {r["case"]:r for r in manifest}
    if len(cases) != len(manifest):
        raise ValueError("Repeated case in manifest")
    latest, superseded = {}, []
    for snapshot, measurements_path, signed_path in a.batch:
        measurements, signed_rows = indexed(Path(measurements_path)), indexed(Path(signed_path))
        for name in dict.fromkeys(k[0] for k in measurements):
            if name not in cases or any((name,m) not in measurements or (name,m) not in signed_rows for m in METHODS):
                raise ValueError(f"Unknown or incomplete pair {name} in {snapshot}")
            if name in latest:
                superseded.append(latest[name])
            latest[name] = paired(cases[name], snapshot, measurements, signed_rows)
    if set(latest) != set(cases):
        raise ValueError(f"Missing complete pair for {len(set(cases)-set(latest))} inventory rows")
    a.output.mkdir(parents=True, exist_ok=True)
    rows = [latest[r["case"]] for r in manifest]
    fields = rows[0].keys()
    write(a.output/"cases.tsv", fields, rows)
    write(a.output/"superseded.tsv", fields, superseded)
    write_sectors(a.output, rows)


if __name__ == "__main__":
    main()
