#!/usr/bin/env python3
"""Evaluate vanishing SPINAS scattering weights without training an empty survey."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

from sector import channels, ENERGY, HERE, ZERO, angles

ROOT = HERE.parents[2]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("index", type=int, choices=range(49,55))
    p.add_argument("directory", type=Path)
    p.add_argument("--build", type=Path, required=True)
    p.add_argument("--spinas", type=Path, required=True)
    args = p.parse_args()
    row = channels()[args.index]
    if row not in ZERO:
        raise ValueError(row)
    a,b,c,d = row.split()
    proj = args.directory.resolve()
    if proj.exists():
        p.error("Use a fresh directory")
    subprocess.run([args.build/"hepcat-loop",ROOT/"models",a,b,c,d,"--spinas",proj], check=True)
    data = json.loads((proj/"integration.json").read_text())
    if data["status"] != "unavailable" or "vanish" not in data["reason"]:
        raise ValueError(data)
    build = proj/"build"
    subprocess.run(["cmake","-S",proj,"-B",build,"-DCMAKE_BUILD_TYPE=Release",
                    "-DHEPCAT_BUILD="+str(args.build.resolve()),
                    "-DSPINAS_ROOT="+str(args.spinas.resolve())], check=True)
    subprocess.run(["cmake","--build",build,"-j2"], check=True)
    neutrino = c.startswith("n")
    if neutrino:
        text = subprocess.check_output([build/"gluon_lepton-run",ROOT/"models"],text=True)
        line, = [t for t in text.splitlines() if t.startswith("gg -> "+c+" pair at 500 GeV")]
    folder = proj/"integration"
    folder.mkdir()
    with (folder/"finite.tsv").open("w") as fp:
        writer = csv.writer(fp,delimiter="\t",lineterminator="\n")
        writer.writerow(("order","cosine","weight","square"))
        for order,z,w in angles():
            if not neutrino:
                key = c+d if a=="G" else a+b+c+d
                text = subprocess.check_output([build/"pair-run",ROOT/"models",key,
                                                str(ENERGY),str(z)], text=True)
                line, = [t for t in text.splitlines() if "averaged |M|^2 =" in t]
            val = float(line.split("=")[-1])/(2 if c==d else 1)
            if not 0 <= val <= 2.e-30:
                raise ValueError((z, val))
            writer.writerow((order,z,w,val))


if __name__=="__main__":
    main()
