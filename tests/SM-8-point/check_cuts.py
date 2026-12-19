"""Audit a partial residue report. Skips never contribute to the checked count."""
import argparse
import csv
import json
from pathlib import Path
import re
import runpy

sample = runpy.run_path(str(Path(__file__).with_name("sample.py")))
sm = sample["sm"]


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def expected_parents(legs, root=sample["ROOT"]):
    """Return every possible seven-particle input for each numbered pair."""
    anti, _, _ = sm.read_particles(root / "models/prtcls1.mdl")
    pairs = sample["cubic_pairs"](sm.read_vertices(root / "models/amps1.mdl", anti), anti)
    blocked = sample["known_parents"]({sm.species(p): sm.species(a) for p, a in anti.items()})
    possible = set()
    for i, j, _, names in sample["parents"](legs, pairs):
        if names in blocked:
            raise ValueError(f"Known seven-point parent {names} on legs {i+1}, {j+1}")
        possible.add(((i+1, j+1), names))
    return possible


def check(directory, state, seed, possible, *, inventory=None):
    """A propagator is identified by both the subset and the internal mass."""
    allowed = read((inventory or directory) / "allowed.tsv")
    required = {r["label"]: int(r["needs_seven"]) for r in allowed}
    if len(required) != len(allowed):
        raise ValueError("Repeated channel in pole inventory")
    meta, = read(directory / "audit.tsv")
    if (meta["mode"] != "residues" or meta["status"] != "AVAILABLE_PASS" or
            int(meta["seed"]) != seed or int(meta["state"]) != state or
            int(meta["nonphysical"]) or int(meta["allowed_poles"]) != len(allowed)):
        raise ValueError("Missing or inconsistent partial residue audit")
    per_cut = int(meta["samples_per_cut"])
    if per_cut < 4:
        raise ValueError("Fewer than four cut branches requested")
    checked = {3: 0, 4: 0}
    skipped = probes = vanishing = 0
    other = {"Reference", "PoleLocations"}
    for r in read(directory / "residues.tsv"):
        if r["kind"] in other and r["status"] == "PASS":
            other.remove(r["kind"])
            continue
        label = r["label"]
        if r["kind"] not in ("Physical", "Spurious") or label not in required:
            raise ValueError(f"Unexpected check or repeated residue {label}")
        missing = required.pop(label)
        subset = re.fullmatch(r"PropDen\[Mom\[Multiparticle\[([1-8](?:,[1-8])+)\]\],.+\]", label)
        if not subset:
            raise ValueError(f"Malformed propagator {label}")
        pair = tuple(map(int, subset[1].split(",")))
        count = len(pair)
        if tuple(sorted(set(pair))) != pair or missing != int(count == 2):
            raise ValueError(f"Inconsistent partition {label}")
        samples = int(r["samples"])
        if count == 2:
            parents = re.findall(r"\{([^{}]+)\}", r["detail"])
            if (r["kind"] != "Physical" or r["status"] != "SKIPPED" or samples or not parents or
                    any((pair, sample["species_key"](s.split(","))) not in possible for s in parents)):
                raise ValueError(f"Unexplained or incorrectly counted skip {r}")
            skipped += 1
        elif count in checked and r["status"] == "PASS" and samples >= per_cut:
            if r["kind"] == "Spurious":
                if not r["detail"].startswith("Vanishing residue on an unlisted channel"):
                    raise ValueError(f"Missing zero-residue evidence for {label}")
                # The SM checks use three exact parameter choices. A missing
                # denominator must not reduce the number of charts tested.
                color = re.search(r"\(([1-9]\d*) independent color projections\)$", r["detail"])
                projections = int(color[1]) if color else 1
                if samples < 3 * per_cut * projections:
                    raise ValueError(f"Insufficient zero-residue probes for {label}")
                vanishing += 1
            checked[count] += 1
            probes += samples
        else:
            raise ValueError(f"Incomplete residue {r}")
    if (required or other or skipped != int(meta["skipped"]) or not skipped or
            vanishing != int(meta.get("vanishing", vanishing)) or
            sum(checked.values()) != int(meta["checked"]) + vanishing or not sum(checked.values())):
        raise ValueError(f"Incomplete coverage in {directory}")
    return dict(four_by_six=checked[3], five_by_five=checked[4],
                skipped_three_by_seven=skipped, samples=probes, zero_targets=vanishing)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuts", type=Path, required=True)
    parser.add_argument("--legs", nargs=8, required=True)
    parser.add_argument("--seed", type=int, required=True)
    args = parser.parse_args()
    options = expected_parents(args.legs)
    count = 2 ** sum(p in ("A", "G") for p in args.legs)
    print(json.dumps([check(args.cuts / str(n), n, args.seed, options)
                      for n in range(count)], indent=2))
