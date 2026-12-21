#!/usr/bin/env python3
"""Complex model-1 Higgs amplitudes from a private MG5_aMC export."""
import argparse
import csv
from itertools import product
from math import isfinite, fsum
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/"neutral-decay-zero-madloop"))
import zeros

# Generate decays rather than crossed production. Both photon orders and
# the complete Z-photon mixing contribution are retained.
channels = {
    "aa": ("h > a a", "QED", (44, 10, 0)),
    "za": ("h > z a", "QED", (44, 10, 2)),
    "gg": ("h > g g", "QCD", (12, 6, 0)),
}


def export(mg, ufo):
    zeros.CHANNELS = channels
    zeros.generate(mg, ufo)


def compile_probe(name):
    process, order, (loops, rational, poles) = channels[name]
    if f"0 Born, {loops} loops, {rational} R2, {poles} UV" not in Path(name+".log").read_text():
        raise ValueError("Unexpected loop classes in "+name)
    root = Path(name)
    folder, = (root/"SubProcesses").glob("PV*")
    source = (folder/"loop_matrix.f").read_text()
    ident = 1 if name == "za" else 2
    flow = (folder/"compute_color_flows.f").read_text()
    if (f"Process: {process} [ noborn = {order} ]" not in source
            or not re.search(r"DATA IDEN/\s*"+str(ident)+"/", source)
            or not all(x in flow for x in ("NLOOPFLOWS=1)", "NLOOPAMPSO=1)",
                                            "COMMON/ML5_0_0_1_JAMPL/JAMPL"))):
        raise ValueError("Unexpected process, symmetry or color normalization")
    keys = "MU MD MS MC MB MT".split()
    if name != "gg":
        keys += "ME MM MTA MW".split()
    vertices = "".join(f.read_text() for f in folder.glob("coef_construction_*.f"))
    if not all(re.search(r"\bMDL_"+key+r"\b", vertices) for key in keys):
        raise ValueError("Missing physical species in "+name)
    config, = (folder/"MadLoop5_resources").glob("*HelConfigs.dat")
    shutil.copyfile(config, name+".spins")
    model = root/"Source"
    card = root/"Cards/param_card.dat"
    values = zeros.inputs()
    text = re.sub(r"(# aS) \(Note: .*$", r"\1", card.read_text(), flags=re.M)
    text = zeros.physical.set_card(text, {k: x for k, x in values.items() if k != "MU_R"})
    if any(float(line.split()[2]) for line in text.splitlines() if line.startswith("DECAY ")):
        raise ValueError("Expected zero widths")
    card.write_text(text)
    # MadEvent compiles the card. Retain all digits at both precisions.
    with Path(name+".build").open("w") as log:
        def make(directory, *targets):
            subprocess.run(["make", "-j1", *targets], cwd=directory, check=True,
                           stdout=log, stderr=subprocess.STDOUT)

        make(model, "param_card.inc")
        include = model/"param_card.inc"
        data = include.read_text()
        for label, value in values.items():
            key = label.upper() if label in ("MU_R", "aS", "aEWM1") else "MDL_"+label.upper()
            for symbol, num in ((key, ("%.17e" % value).replace("e", "D")),
                                ("MP__"+key, repr(value)+"_16")):
                data, count = re.subn(r"(?m)^( +"+symbol+" = ).*$", r"\g<1>"+num, data)
                if count != 1:
                    raise ValueError("Missing compiled parameter "+symbol)
        include.write_text(data)
        (model/"MODEL/rw_para.o").unlink(missing_ok=True)
        module = Path("MG/vendor/CutTools/includects/avh_olo_forcuttools.mod")
        shutil.copyfile(module, folder/module.name)
        driver = (zeros.HERE/"decay.f").read_text().replace("@PREFIX@", "ML5_0_0_1_")
        driver = driver.replace("MUFACTOR*MDL_MZ", "MUFACTOR*MDL_MW")
        driver = driver.replace("ANY(PMASS(2:3).NE.ZERO)", "PMASS(3).NE.ZERO")
        driver = driver.replace("E=PMASS(1)/2D0", "E=(PMASS(1)**2-PMASS(2)**2)/(2D0*PMASS(1))")
        driver = driver.replace("P(:,2)=(/E,", "P(:,2)=(/PMASS(1)-E,")
        (folder/"check_sa.o").unlink(missing_ok=True)
        (folder/"check_sa.f").write_text(driver)
        make(model, "libmodel", "libdhelas")
        make(folder, "check")
    return folder


def scan(name, folder, scale, angle, mode):
    spins = [tuple(map(int, s.split())) for s in Path(name+".spins").read_text().splitlines()]
    expected = list(product([0], (-1, 0, 1) if name == "za" else (-1, 1), (-1, 1)))
    if sorted(spins) != expected:
        raise ValueError("Unrecognized spins in "+name)
    path = Path(f"{name}-{scale}-{angle}-{mode}.raw")
    if folder:
        card = Path(name, "Cards/MadLoopParams.dat")
        text = re.sub(r"(?m)^(#\w+\n)!", r"\1", card.read_text())
        for key, value in dict(MLReductionLib=1, HelicityFilterLevel=0,
                               UseLoopFilter=".FALSE.", WriteOutFilters=".FALSE.",
                               CTModeInit=1, CTModeRun=mode, UseQPIntegrandForCutTools=".TRUE.").items():
            text, count = re.subn(r"(?m)^#"+key+"\n.*$", "#"+key+"\n"+str(value), text)
            if count != 1:
                raise ValueError(key)
        card.write_text(text)
        with path.open("w") as log:
            subprocess.run(["./check"], cwd=folder, input=f"{len(spins)} {angle} {scale}\n",
                           text=True, stdout=log, stderr=subprocess.STDOUT, check=True)
    return path, spins


def check(name, folder, scale, angle, mode, raw_csv):
    path, spins = scan(name, folder, scale, angle, mode)
    text = path.read_text()
    for key, expected in [("MLReductionLib", 1), ("CTModeRun", mode), ("UseLoopFilter", "F"),
                          ("UseQPIntegrandForCutTools", "T"), ("HelicityFilterLevel", 0)]:
        if not re.search(r"(?m)^ +> "+key+r"\s*=\s*"+str(expected)+r"\s*$", text):
            raise ValueError("Unexpected "+key+" in "+str(path))
    p = zeros.inputs()
    mu = p["MW"]*scale
    expected = [p["MH"], p["MZ"], p["MW"], p["MH"], p["MT"], mu, p["aEWM1"], p["aS"]]
    settings, = [line for line in text.splitlines() if line.startswith("INPUT")]
    if list(map(float, settings.split()[1:])) != expected:
        raise ValueError("Wrong inputs in "+str(path))
    answers = [s.split()[1:] for s in text.splitlines() if s.startswith("ANSWER")]
    if [int(s[0]) for s in answers] != [-1, *range(1, len(spins)+1)]:
        raise ValueError("Incomplete helicity scan in "+str(path))
    total, fixed = None, []
    rows = []
    for index, *values, status in answers:
        if int(status) != 120 or not all(map(isfinite, map(float, values))):
            raise ValueError("Failed reduction in "+str(path))
        born, sq, sp, dp, *amps = map(float, values)
        if born or sq < 0:
            raise ValueError("Unexpected squared amplitude in "+str(path))
        common = (name, mu, angle, mode, index, status, sq, sp, dp)
        if index == "-1":
            total = (sq, sp, dp)
            raw_csv.writerow((*common, *([""]*8)))
            continue
        fixed.append((sq, sp, dp))
        _, h1, h2 = spins[int(index)-1]
        raw_csv.writerow((*common, 2*h1, 2*h2, *amps))
        finite, single, double = (complex(*amps[i:i+2]) for i in (0, 2, 4))
        # Form a color and symmetry check independently of HEPCAT.
        k = .5 if name == "aa" else 1.
        calc = (abs(finite)**2, 2*(finite.conjugate()*single).real,
                abs(single)**2+2*(finite.conjugate()*double).real)
        bound = max(sq, abs(sp), abs(dp), *map(abs, calc))
        if max(abs(k*x-y) for x, y in zip(calc, fixed[-1])) > 1.e-11*bound:
            raise ValueError("Inconsistent color flow in "+str(path))
        # Remove the transverse polarization phase. Convert the color basis
        # from Tr(T^a T^b) to delta^ab. Remove IDEN only from the square.
        A = -finite/(2 if name == "gg" else 1)
        rows.append((name, mu, angle, 2*h1, 2*h2, A.real, A.imag,
                     sq*(1 if name == "za" else 2), abs(single), abs(double)))
    for entries, result in zip(zip(*fixed), total):
        if abs(fsum(entries)-result) > 1.e-11*max(map(abs, entries)):
            raise ValueError("Inconsistent spin sum in "+str(path))
    return rows


def generate(args):
    if not (args.reuse or args.replay):
        export(args.mg, args.ufo)
    with open("madloop.csv", "w") as norm, open("raw.csv", "w") as raw:
        output = csv.writer(norm, lineterminator="\n")
        output.writerow("channel mu cosine h1 h2 re im square".split())
        raw_csv = csv.writer(raw, lineterminator="\n")
        raw_csv.writerow(("channel mu cosine mode index status square single_square double_square "
                          "h1 h2 re im single_re single_im double_re double_im").split())
        for name in channels:
            folder = None if args.replay else compile_probe(name)
            rows = []
            for scale, angle, mode in product((1, 2), (1., .6), (4, 5)):
                spins = check(name, folder, scale, angle, mode, raw_csv)
                rows.extend(spins)
                if mode == 4:
                    output.writerows(s[:-2] for s in spins)
            ref = complex(*rows[0][5:7])
            delta = max(abs(complex(*r[5:7])-(ref if r[3] == r[4] else 0)) for r in rows)
            poles = max(max(r[-2:]) for r in rows)
            print(name, len(rows), "spins. Max finite variation and raw pole in GeV",
                  delta, poles, flush=True)
            if not abs(ref) or max(delta, poles) > 1.e-11*abs(ref):
                raise ValueError("Angular, scale, precision or pole check failed in "+name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mg", type=Path)
    parser.add_argument("ufo", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--reuse", action="store_true", help="rebuild existing projects")
    modes.add_argument("--replay", action="store_true", help="read saved raw logs and spin lists")
    generate(parser.parse_args())
