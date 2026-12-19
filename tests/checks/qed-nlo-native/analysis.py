#!/usr/bin/env python3
"""Extract one signed rate and native MadFKS timings per Events/run_* directory.

Run from the repository root, for example

    python3 tests/checks/qed-nlo-native/analysis.py WORK/NLO_*/Events/run_*

The Fortran driver records cpu_time() per integration job. The shell
wrapper records elapsed seconds rounded to integers. Sum these across
jobs, separating grid preparation and production. Neither includes process
generation, compilation, pole checks or soft tests. For concurrent runs
the sum of worker elapsed times is not the wall time of a parallel job.
"""
import argparse
import csv
import math
from pathlib import Path
import re
import sys


def number(value):
    out = float(value.replace("D", "E").replace("d", "e"))
    if not math.isfinite(out):
        raise ValueError(f"Nonfinite MadFKS result {value!r}")
    return out


def stage(path):
    """Read every completed worker log. A partial run is not a timing."""
    text = path.read_text(errors="replace")
    workers = text.count("LOG file for integration channel")
    cpu = re.findall(r"Time spent in Total\s*:\s*(\S+)", text)
    elapsed = re.findall(r"Time in seconds:\s*(\d+)", text)
    if not workers or len(cpu) != workers or len(elapsed) != workers:
        raise ValueError(f"Missing or incomplete MadFKS logs in {path}")
    rescued = re.findall(r"Unstable PS point \(and rescued\):\s*(\d+)", text)
    exceptional = re.findall(r"Exceptional PS point \(unstable and not rescued\):\s*(\d+)", text)
    if len(rescued) != workers or len(exceptional) != workers:
        raise ValueError(f"Missing or incomplete MadLoop stability report in {path}")
    return (sum(map(number, cpu)), sum(map(int, elapsed)), workers,
            sum(map(int, rescued)), sum(map(int, exceptional)))


def analyze_logs(folder, *, details=False):
    """Return integration CPU seconds and MadLoop counts for both stages."""
    folder = Path(folder)
    grid = stage(folder / "alllogs_0.html")
    production = stage(folder / "alllogs_1.html")
    result = dict(grid_cpu_s=grid[0], production_cpu_s=production[0], cpu_s=grid[0]+production[0],
                  rescued=grid[3]+production[3], unrescued=grid[4]+production[4])
    if details:
        result.update(worker_elapsed_s=grid[1]+production[1],
                      grid_workers=grid[2], production_workers=production[2])
    return result


def analyze(folder):
    summary = (folder / "summary.txt").read_text()
    process = re.search(r"(?m)^\s*Process\s+(.+?)\s+QED", summary)
    if not process:
        raise ValueError(f"Missing QED reaction in {folder}")
    tokens = {"a": "a", "e-": "e", "e+": "E", ">": ""}
    legs = "".join(tokens[t] for t in process[1].split())
    banner, = folder.glob("*_banner.txt")
    seed = int(re.search(r"(?m)^\s*(\d+)\s*=\s*iseed\b", banner.read_text())[1])
    lines = (folder / "res_1.txt").read_text().strip().splitlines()
    # The first total is the integral of |weight|. Use the second.
    if not (lines[-2].split()[1] == lines[-1].split()[1] == "+-"):
        raise ValueError(f"Missing signed and absolute estimates in {folder}")
    fields = lines[-1].split()
    rate, error = number(fields[0]), number(fields[2])
    if error <= 0:
        raise ValueError(f"Invalid MadFKS error in {folder}")
    return dict(process=legs, seed=seed, rate_pb=rate, error_pb=error,
                **analyze_logs(folder, details=True), run=str(folder))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+", type=Path, help="Events/run_* directories")
    writer = None
    for folder in parser.parse_args().runs:
        row = analyze(folder)
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row.keys(), delimiter="\t",
                                    lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)


if __name__ == "__main__":
    main()
