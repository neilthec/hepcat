"""Rebuild the independent ten-point QED reference, print a model row, or export a spinor table.

The native HEPCAT executable does the on-shell sewing and spin sums.
The five archived polynomials have open external photon polarizations.
Helicity and reference projections are applied after the signed permutations.
"""
import argparse
import gzip
import importlib
import itertools
import json
import math
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parent
TOOLS = TESTS / "benchmarks" / "publication-qed"
sys.path.insert(0, str(TOOLS))
poly = importlib.import_module("contracted-polynomials")
formatter = importlib.import_module("write-contracted-models")
spinors = importlib.import_module("contracted-table")
check_weights = importlib.import_module("check-contracted-symmetry").check_external_weights


def particles(pairs):
    charged = ["e", "E", "E", "e"] if pairs == 2 else ["e", "E"] * pairs
    return charged + ["A.+"] * (10 - len(charged))


def load(directory, pairs):
    with gzip.open(directory / f"10-{pairs}.json.gz", "rt") as stream:
        data = json.load(stream)
    photons = 10 - 2*pairs
    if (data["particles"] != particles(pairs) or data["charge_power"] != 8
            or data["sqrt_two_power"] != photons
            or data["permutation_order"] != math.factorial(pairs)**2 * math.factorial(photons)):
        raise ValueError("Unexpected external particles, coupling or permutation order")
    return data


@lru_cache(maxsize=2)
def model_signatures(number):
    """Particle and helicity content of actual usable lower amplitudes."""
    found = set()
    with (TESTS.parent / "models" / f"amps{number}.mdl").open() as source:
        for row in source:
            fields = [s.strip() for s in row.split("|")]
            legs = tuple(s for s in fields[:-2] if s)
            if (legs and all(s in ("e", "E", "A.+", "A.-") for s in legs)
                    and fields[-1] not in ("", "0") and "PendingConstructiveDerivation" not in fields[-1]):
                found.add(tuple(sorted(legs)))
    return frozenset(found)


def channels(data, lower, negatives):
    """Enumerate both sides of every cut in actual lower-point model rows."""
    legs = data["particles"].copy()
    if negatives:
        legs[-negatives:] = ["A.-"] * negatives
    n = len(legs)
    expected = set()
    for length in range(2, n // 2 + 1):
        for indices in itertools.combinations(range(n), length):
            if 2 * length == n and 0 not in indices:
                continue
            left = [legs[i] for i in indices]
            right = [name for i, name in enumerate(legs) if i not in indices]
            for a, b in (("e", "E"), ("E", "e"), ("A.+", "A.-"), ("A.-", "A.+")):
                if tuple(sorted(left + [a])) in lower and tuple(sorted(right + [b])) in lower:
                    expected.add((a.startswith("A."), tuple(i + 1 for i in indices)))
    return expected


def check_channels(data):
    # A sum over the entire permutation group includes every image of a seed
    # pole. For a single pole the orbit is characterized by the species counts
    # on the two sides, up to taking the complementary subset.
    legs = data["particles"]
    def orbit(photon, indices):
        counts = Counter(legs[i-1] for i in indices)
        other = Counter(legs) - counts
        return (photon, tuple(sorted((tuple(sorted(counts.items())), tuple(sorted(other.items()))))))
    occurrences = Counter()
    total_products = 0
    for fraction in data["fractions"]:
        multiplicity, remainder = divmod(data["permutation_order"], fraction["divisor"])
        poles = fraction["poles"]
        if remainder or len(poles) != len(legs) - 3 or len(set(poles)) != len(poles):
            raise ValueError("Invalid pole product or permutation multiplicity")
        total_products += multiplicity
        for denominator in fraction["poles"]:
            occurrences[orbit(denominator[0] == "s", poly.indices(denominator[1:]))] += multiplicity
    if total_products != data["pole_products"]:
        raise ValueError("Incorrect total number of pole products")
    # Enumerate all images explicitly at the level of single poles only.
    poles = set()
    for length in range(2, len(legs)//2 + 1):
        for subset in itertools.combinations(range(1,len(legs)+1), length):
            if 2 * length == len(legs) and 1 not in subset:
                continue
            for photon in (False, True):
                if orbit(photon, subset) in occurrences:
                    poles.add((photon, subset))
    for number in (4, 5):
        lower = model_signatures(number)
        for negatives in range(data["sqrt_two_power"] + 1):
            expected = channels(data, lower, negatives)
            if expected != poles:
                raise ValueError(f"Model {number}, {negatives} negative: missing {expected-poles}, extra {poles-expected}")
    # Cutting any one propagator gives independently labeled products on
    # its two sides. Count these using the previous constructive catalog.
    lower_counts = {(r["legs"], r["pairs"]): r["pole_products"]
                    for r in json.loads((TOOLS / "contracted-validation.json").read_text())}
    lower_counts[3, 1] = 1
    expected_counts = Counter()
    for photon, subset in poles:
        charged = sum(legs[j-1] in ("e","E") for j in subset)
        other = 2 * legs.count("e") - charged
        left = (len(subset)+1, (charged + int(not photon))//2)
        right = (len(legs)-len(subset)+1, (other + int(not photon))//2)
        expected_counts[orbit(photon, subset)] += lower_counts[left] * lower_counts[right]
    if expected_counts != occurrences:
        raise ValueError("Pole-product multiplicities disagree with lower-point factorization")
    return len(poles)


def reconstruct(executable, output):
    executable = executable.resolve()
    output.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        blocks = Path(tmp) / "blocks"
        subprocess.run([sys.executable, TESTS / "checks/reconstruction-block-inputs.py",
                        TESTS.parent, blocks, "--external-numerators"], check=True)
        for pairs in range(1, 6):
            with tempfile.TemporaryDirectory(dir=tmp) as sector:
                raw = Path(sector) / "raw"
                subprocess.run([executable, "--external", blocks, raw, *particles(pairs)], check=True)
                data = poly.catalog(raw)
                check_weights(data)
                pole_count = check_channels(data)
                path = output / f"10-{pairs}.json.gz"
                encoded = json.dumps(data, separators=(",", ":")).encode() + b"\n"
                path.write_bytes(gzip.compress(encoded, mtime=0))
                print(f"{pairs} pair(s), {pole_count} physical channels: {path}", flush=True)


def model_row(data, helicities, preference, kernel):
    photons = data["sqrt_two_power"]
    legs = data["particles"][:len(data["particles"]) - photons] + ["A."+h for h in helicities]
    coupling = "EE^8" + (f"*Sqrt[2]^{photons}" if photons else "")
    body = formatter.row_body(legs, preference == "AllPhysical", kernel)
    return " | ".join([*legs, coupling, body])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", type=Path, default=HERE)
    actions = parser.add_subparsers(dest="command", required=True)
    build = actions.add_parser("rebuild-reference", aliases=["construct"], help="rebuild the five reference sectors using the dedicated QED sewing driver")
    build.add_argument("sewing_executable", type=Path)
    build.add_argument("destination", type=Path)
    row = actions.add_parser("row", help="print one HEPCAT model row, with actual leg numbers")
    row.add_argument("pairs", type=int, choices=range(1,6))
    row.add_argument("preference", choices=("AllPhysical", "AllSpurious"))
    row.add_argument("helicities", nargs=argparse.REMAINDER, metavar="HELICITIES")
    rows = actions.add_parser("rows", help="print the ten-point section of a HEPCAT amplitude table")
    rows.add_argument("preference", choices=("AllPhysical", "AllSpurious"))
    table = actions.add_parser("spinors", help="write the polynomial table for the native numerical checks")
    table.add_argument("pairs", type=int, choices=range(1,6))
    actions.add_parser("check", help="check every external weight and the physical channel inventory")
    args = parser.parse_args()
    if args.command in {"rebuild-reference", "construct"}:
        reconstruct(args.sewing_executable, args.destination)
    elif args.command == "row":
        data = load(args.catalog, args.pairs)
        helicities = args.helicities[0] if args.helicities else ""
        photons = data["sqrt_two_power"]
        if len(args.helicities)>1 or len(helicities)!=photons or set(helicities)-{"+","-"}:
            parser.error(f"Supply one string of {photons} helicities, using + and -")
        print(model_row(data, helicities, args.preference, formatter.kernel(data)))
    elif args.command == "rows":
        print(" | ".join([*(f"P{i}" for i in range(1,11)), "Factor", "Amplitude/Factor"]))
        for pairs in range(1,6):
            data = load(args.catalog, pairs)
            kernel = formatter.kernel(data)
            photons = data["sqrt_two_power"]
            for negatives in range(photons+1):
                helicities = "+"*(photons-negatives) + "-"*negatives
                print(model_row(data, helicities, args.preference, kernel))
    elif args.command == "spinors":
        spinors.write_table(load(args.catalog, args.pairs), sys.stdout)
    else:
        for pairs in range(1,6):
            data = load(args.catalog, pairs)
            check_weights(data)
            print(f"{pairs} pair(s): {check_channels(data)} physical channels, external weights verified", flush=True)


if __name__ == "__main__":
    main()
