#!/usr/bin/env python3
"""Opt-in, serial export and syntax checks for the SM pair clients."""

import argparse
import csv
from itertools import product
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
QUARKS = ("u", "c", "t", "d", "s", "b")
MASSIVE = ("e", "m", "l") + QUARKS
NEUTRINOS = ("ne", "nm", "nl")
UP = ("u", "c", "t")
EXAMPLES = {("W+A", "ne"): 36, ("Zh", "t"): 36, ("GG", "t"): 144}
ORDERS = ("tree", "ew", "qcd")


def cases():
    for beam in ("AA", "AZ", "Ah", "ZZ", "Zh", "hh"):
        yield from product([beam], MASSIVE)
    for sign in ("+", "-"):
        for beam in ("A", "Z", "h", "G"):
            for f in (UP if beam == "G" else NEUTRINOS + UP):
                yield "W" + sign + beam, f if sign == "+" else f.capitalize()
    yield from product(["W+W-"], NEUTRINOS + MASSIVE)
    yield from product(["GA", "GZ", "Gh", "GG"], QUARKS)


def verify_slots(folder, beam, field):
    """Read the dynamic selectors and check the full linear spin table."""
    def pol(p):
        return "h" if p == "h" else ("xy" if p in ("A", "G") else "xyL")

    first, second = (beam[:2], beam[2:]) if beam.startswith("W") else beam
    expected = set(product(pol(first), pol(second), ("-1", "1"), ("-1", "1")))
    with (folder / "linear.tsv").open() as f:
        slots = {}
        for row in csv.DictReader(f, delimiter="\t"):
            key = tuple(row[k] for k in ("p1", "p2", "h3", "h4"))
            if (row["process"], row["field"]) != (beam, field) or key not in expected:
                raise ValueError(f"Unexpected or duplicate spin {key}")
            expected.remove(key)
            selector = [row["LoopInput" + side + axis] for side in ("First", "Second")
                        for axis in "XYL"]
            selector += [row["LoopInputFermion"], row["LoopInputAntifermion"]]
            values = [str(int(p == axis)) for p in key[:2] for axis in "xyL"]
            values += [str(int(h == "1")) for h in key[2:]]
            phase = ("1", "I", "-1")[key[:2].count("y")]
            if values != selector or phase != row["phase"]:
                raise ValueError(f"Bad spin selector {key}")
            slots[key] = [phase] + selector
    if expected:
        raise ValueError(f"Missing spins {expected}")
    return slots


def prepare_born(folder, beam, field, slots):
    """Project the exported trees on the independent signed spin grid."""
    if (beam, field) not in EXAMPLES:
        return 0
    group = {"W+A": "charged-current-boson", "Zh": "neutral-charged", "GG": "gluon-quark"}[beam]
    source = HERE.parent / (group + "-reference") / "reference.csv"
    expected = set(product((300 if beam == "W+A" else 400, 500, 800),
                           (1, 2, 3) if beam == "GG" else (1,),
                           (spin for spin in slots if beam != "W+A" or spin[2] == "-1")))
    with source.open() as f, (folder / "born.tsv").open("w") as output:
        for row in csv.DictReader(f):
            if (row["process"], row["field"], row["sector"]) != (beam, field, "ew"):
                continue
            spin = tuple(row[k] for k in ("p1", "p2", "h3", "h4"))
            color = int(row.get("color", 1))
            energy = int(float(row["energy"]))
            expected.remove((energy, color, spin))
            cosine = round(100 * float(row["cosine"]))
            values = [row[k].replace("e", "*^") for k in ("born_re", "born_im")]
            print(color, energy, cosine, *slots[spin], *values, sep="\t", file=output)
    if expected:
        raise ValueError(f"Incomplete signed controls {expected}")
    return EXAMPLES[beam, field]


def run(cmd, cwd=ROOT, **kwargs):
    result = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, errors="replace", **kwargs)
    if result.returncode:
        raise RuntimeError(f"{cmd[0]} exited with {result.returncode}\n{result.stdout[-1800:]}")
    return result.stdout


def check_tex(folder, engine):
    # Ask TeX to typeset each actual math row. Do not build a single
    # page-sized aligned block or render a PDF of thousands of definitions.
    with (folder / "check.tex").open("w") as out:
        print(r"\documentclass{article}\usepackage{amsmath,amssymb}\begin{document}", file=out)
        for path in sorted((folder / "formulas").glob("*.tex")):
            count = 0
            with path.open() as inp:
                for row in inp:
                    math = row.strip().removesuffix(r"\\").replace(" &= ", " = ", 1)
                    if math:
                        print(r"\setbox0=\hbox{$\scriptscriptstyle " + math + "$}", file=out)
                        count += 1
            if not count:
                raise ValueError(f"No math rows in {path}")
        print(r"\end{document}", file=out)
    run([engine, "-interaction=nonstopmode", "-halt-on-error", "-draftmode",
         "-no-shell-escape", "check.tex"], cwd=folder)


def check_family(folder, beam, field, opt):
    start = time.monotonic()
    mode = "gluon-quark" if "G" in beam else "boson-pair"
    run([opt.binary, ROOT / "models", mode, beam, field, "--spinas", folder])
    slots = verify_slots(folder, beam, field)
    nspin = len(slots)
    if field.lower() in NEUTRINOS:
        nspin //= 4 if beam == "W+W-" else 2
    born = prepare_born(folder, beam, field, slots)
    colors = 3 if beam == "GG" else 1
    stem = (beam + "." + field).replace("+", "Plus").replace("-", "Minus")
    actual = set((folder / "formulas").iterdir())
    names = [stem + (f".{c}" if "G" in beam else "") for c in range(1, colors + 1)]
    expected = {folder / "formulas" / f"{name}.{order}.{fmt}"
                for name, order, fmt in product(names, ORDERS, ("wl", "tex"))}
    if actual != expected:
        raise ValueError(f"Unexpected formula set {actual ^ expected}")
    size = sum(path.stat().st_size for path in actual)
    env = dict(os.environ, HEPCAT_PAIR_PROJECT=str(folder), HEPCAT_PAIR_BORN=str(born))
    log = run([opt.kernel, "-script", HERE / "check.wl"], env=env)
    token = f"CHECKED {3 * colors} {born} "
    if not log.splitlines() or not log.splitlines()[-1].startswith(token):
        raise RuntimeError("No completed Wolfram check\n" + log[-1200:])
    residual = log.splitlines()[-1][len(token):]
    check_tex(folder, opt.tex)
    if opt.keep and born:
        shutil.copytree(folder, opt.keep / stem,
                        ignore=shutil.ignore_patterns("born.tsv", "check.tex", "check.aux", "check.log"))
    return [beam, field, len(slots), nspin, colors] + [colors] * 12 + [
        size, born, residual, round(time.monotonic() - start, 3)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--build", type=Path, required=True, help="directory containing hepcat-sm-loop")
    ap.add_argument("--wolfram-kernel", default="WolframKernel", help="Wolfram kernel executable")
    ap.add_argument("--pdflatex", default="pdflatex", help="pdfLaTeX executable")
    ap.add_argument("--examples", action="store_true", help="only W+A to ne E, Zh to t T, GG to t T")
    ap.add_argument("--keep", type=Path, help="save those three example exports in a new directory")
    opt = ap.parse_args()
    opt.binary = opt.build.resolve() / "hepcat-sm-loop"
    opt.kernel = shutil.which(opt.wolfram_kernel)
    opt.tex = shutil.which(opt.pdflatex)
    if not opt.binary.is_file() or not opt.kernel or not opt.tex:
        ap.error("Provide a build of hepcat-sm-loop, a licensed WolframKernel and pdfLaTeX")
    # Resolve before changing the working directory for either interpreter.
    opt.kernel, opt.tex = map(os.path.abspath, (opt.kernel, opt.tex))
    if opt.keep:
        opt.keep.mkdir(parents=True, exist_ok=False)
    work = ROOT / "tests" / "results"
    work.mkdir(exist_ok=True)
    plan = list(EXAMPLES if opt.examples else cases())
    if not opt.examples and (len(plan) != 132 or len(set(plan)) != 132):
        raise ValueError("Expected exactly 132 distinct choices")
    table = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    table.writerow(["beam", "field", "slots", "physical_spins", "colors"] +
                   ["_".join(p) for p in product(("wl", "tex"), ORDERS, ("written", "parsed"))] +
                   ["bytes", "born_rows", "max_born_abs", "seconds"])
    spins = files = born = 0
    for index, (beam, field) in enumerate(plan, 1):
        print(f"{index}/{len(plan)} {beam} {field}", file=sys.stderr, flush=True)
        with tempfile.TemporaryDirectory(dir=work, prefix="boson-export-") as tmp:
            row = check_family(Path(tmp), beam, field, opt)
        table.writerow(row)
        sys.stdout.flush()
        spins += row[3]
        files += 3 * row[4]
        born += row[-3]
    if (spins, files, born) != ((40, 15, 216) if opt.examples else (2427, 432, 216)):
        raise ValueError(f"Unexpected totals {spins}, {files}, {born}")
    print(f"Passed {spins} physical spin choices, {files} files of each type, "
          f"{born} signed tree coefficients.", file=sys.stderr)


if __name__ == "__main__":
    main()
