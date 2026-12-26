"""Audit post-freeze nine-point residue checks without a lower amplitude table.

The runner records a split per intermediate state and a signed test per pole
location. For example, if both photon helicities and both gluon helicities
contribute to the same pole, the audit requires all four products but counts
one residue of their coherent sum.
"""
import csv
from functools import lru_cache
from pathlib import Path
import re


def read(path):
    with path.open(newline="") as source:
        rows = list(csv.DictReader(source, delimiter="\t", quoting=csv.QUOTE_NONE))
    if not rows or any(None in row or None in row.values() for row in rows):
        raise ValueError(f"Empty or malformed table {path}")
    return rows


@lru_cache(maxsize=1)
def particles():
    """Map the intermediate name to its partner and exact HEPCAT mass label."""
    path = Path(__file__).resolve().parents[2] / "models/prtcls1.mdl"
    result = {}
    for line in path.read_text().splitlines()[3:]:
        if "|" not in line:
            continue
        fields = [value.strip() for value in line.split("|")]
        name, anti, mass = fields[1], fields[2], fields[5]
        if mass != "0":
            mass = f'ModelParameter["{mass}","SM","Real"]'
        result[name] = anti, mass
        result[anti] = name, mass
    return result


def inventory(directory, meta, legs):
    """Check the ordered partitions and every freshly constructed factor."""
    ports, needed, poles = set(), set(), {}
    for row in read(directory / "splits.tsv"):
        label, port, partner = row["label"], row["port"], row["partner"]
        match = re.fullmatch(r"PropDen\[Mom\[Multiparticle\[([1-9](?:,[1-9]){1,3})\]\],(.+)\]", label)
        if not match or particles().get(port) != (partner, match[2]):
            raise ValueError(f"Wrong mass or intermediate state for {row}")
        side = tuple(map(int, match[1].split(",")))
        if side != tuple(sorted(set(side))) or (side, port) in ports:
            raise ValueError(f"Repeated or malformed partition {row}")
        ports.add((side, port))
        poles[label] = len(side)
        for key, internal in (("left", port), ("right", partner)):
            external = [leg for i, leg in enumerate(legs, 1) if (i in side) == (key == "left")]
            names = sorted([internal] + external)
            if row[key] != ",".join(names):
                raise ValueError(f"Wrong {key} factor for {row}")
            if len(names) > 3:
                needed.add(row[key])
    if int(meta["allowed_poles"]) != len(poles) or int(meta["contributions"]) != len(ports):
        raise ValueError(f"Missing intermediate states in {directory}")
    generated = set()
    for row in read(directory / "parents.tsv"):
        if (row["legs"] in generated or int(row["trees"]) < 1 or int(row["leaves"]) < 1 or
                row["zero"] not in ("0", "1") or (row["zero"] == "1" and int(row["leaves"]) != 1)):
            raise ValueError(f"Invalid lower amplitude {row}")
        generated.add(row["legs"])
    if generated != needed or len(generated) != int(meta["parents"]):
        raise ValueError(f"Missing, extra or duplicate lower amplitudes in {directory}")
    return poles


def projections(detail):
    match = re.search(r" \(([1-9]\d*) independent color projections\)$", detail)
    return int(match[1]) if match else 1


def check(directory, state, seed, legs, *, frozen):
    """Count each physical pole once and reject partial or unbound reports."""
    directory, frozen = Path(directory), Path(frozen)
    meta, = read(directory / "audit.tsv")
    if (len(legs) != 9 or meta["legs"].split(",") != list(legs) or int(meta["state"]) != state or
            int(meta["seed"]) != seed or int(meta["nonphysical"]) or int(meta["skipped"]) or
            meta["status"] != "PASS" or int(meta["samples_per_cut"]) < 4 or
            Path(meta["frozen"]) != frozen.resolve(strict=True) or int(meta["bytes"]) != frozen.stat().st_size):
        raise ValueError(f"Unexpected state, archive or incomplete audit in {directory}")
    poles = inventory(directory, meta, legs)
    counts = {2: 0, 3: 0, 4: 0}
    raw = (directory / "validation.txt").read_text()
    header, rows = raw.split("\nKind\tLabel\tStatus\tSamples\tDetail\n")
    if header.splitlines()[0] != f"Seed {seed}, requested points 100000":
        raise ValueError(f"Unexpected seed or sample count in {directory}")
    builtins, numeric = rows.split("\n\nKind\tStatus\tCompared\t")
    other = {"HighEnergy": "Fixed-angle E^-5", "Reference": "Reference independence",
             "Spurious": "Kinematic denominator cancellation"}
    energy = probes = 0
    for line in builtins.splitlines():
        kind, label, status, samples, detail = line.split("\t")
        n = int(samples)
        if status != "PASS" or n < 0:
            raise ValueError(f"Incomplete check {line}")
        # Three SM parameter choices, with four cut branches or four fixed
        # angles per choice and separate spanning color projections.
        charts = 3 * projections(detail)
        if kind == "Physical":
            if (label not in poles or not detail.startswith("Agrees with the signed sewn product") or
                    n != charts * int(meta["samples_per_cut"])):
                raise ValueError(f"Unexpected, duplicate or incomplete residue {line}")
            counts[poles.pop(label)] += 1
            probes += n
        elif other.pop(kind, None) != label:
            raise ValueError(f"Unexpected or repeated test {line}")
        elif kind == "HighEnergy":
            energy = n
            if n != 4 * charts:
                raise ValueError(f"Incomplete high-energy check {line}")
    if poles or other:
        raise ValueError(f"Missing pole or internal test in {directory}")
    _, line = numeric.splitlines()
    fields = line.split("\t")
    if (len(fields) != 13 or fields[:3] != ["FiniteAmplitude", "PASS", "100000"] or
            not 0 <= int(fields[3]) <= 100000 or int(fields[4]) or fields[11]):
        raise ValueError(f"Incomplete finite-amplitude test in {directory}")
    return dict(three_by_eight=counts[2], four_by_seven=counts[3], five_by_six=counts[4],
                parents=int(meta["parents"]), channels=sum(counts.values()),
                residue_samples=probes, high_energy_samples=energy, finite_points=int(fields[2]))
