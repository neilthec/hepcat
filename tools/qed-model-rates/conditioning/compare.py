#!/usr/bin/env python3
"""Measure collinear conditioning of the two stored e-E-three-photon amplitude rows."""
import argparse
import ctypes as C
import hashlib
import json
import math
import os
from decimal import Decimal, localcontext
from itertools import product
from pathlib import Path
import subprocess
import sys

SOURCE = Path(__file__).resolve().parent
REPOSITORY = SOURCE.parents[2]
ZERO = Decimal(0)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def madgraph_evaluator(library, card):
    if not library.is_file() or not card.is_file():
        raise ValueError("Supply the eeAAA MadGraph fixed-helicity library and its parameter card")
    mg = C.CDLL(str(library))
    try:
        quiet, load_card, evaluate = mg.setparamlog_, mg.setpara_, mg.hepcat_mg_evaluate
    except AttributeError as error:
        raise ValueError("The supplied library lacks the HEPCAT fixed-helicity MadGraph interface") from error
    quiet.argtypes = [C.POINTER(C.c_int)]
    quiet.restype = None
    load_card.argtypes = [C.c_char_p, C.c_size_t]
    load_card.restype = None
    evaluate.argtypes = [C.POINTER(C.c_double), C.POINTER(C.c_int), C.POINTER(C.c_double)]
    evaluate.restype = None
    card_name = os.fsencode(card)
    quiet(C.byref(C.c_int(0)))
    load_card(card_name, len(card_name))

    def squared_rate(incoming):
        # MadGraph takes future-directed outgoing momenta and the opposite photon helicities.
        physical = [float(value) if i < 8 else -float(value) for i, value in enumerate(incoming)]
        momenta = (C.c_double * 20)(*physical)
        total = ZERO
        for electron, positron in product((-1, 1), repeat=2):
            helicities = (C.c_int * 5)(electron, positron, -1, -1, -1)
            answer = C.c_double()
            evaluate(momenta, helicities, C.byref(answer))
            if not math.isfinite(answer.value) or answer.value < 0:
                raise ValueError("MadGraph returned an invalid squared amplitude")
            total += Decimal.from_float(answer.value)
        if not total:
            raise ValueError("MadGraph returned zero for the complete spin sum")
        return total

    return squared_rate


def difference(a, b):
    scale = max(abs(a), abs(b))
    return float(abs(a - b) / scale) if scale else 0.0


def compare(output, evaluate_mg):
    states, rates, precision = {}, {}, None
    for line in output.splitlines():
        tag, *fields = line.split()
        if tag == "precision":
            if precision is not None or len(fields) != 2:
                raise ValueError("Invalid precision record")
            precision = tuple(map(int, fields))
            continue
        exponent = int(fields.pop(0))
        if tag == "P" and len(fields) == 20 and exponent not in rates:
            rates[exponent] = evaluate_mg(fields)
        elif tag == "A" and len(fields) == 8:
            spin, model = map(int, fields[:2])
            key = (exponent, spin, model)
            if key in states:
                raise ValueError(f"Duplicate signed amplitude {key}")
            parts = list(map(Decimal, fields[2:]))
            if not all(value.is_finite() for value in parts):
                raise ValueError(f"Nonfinite signed amplitude at {key}")
            states[key] = [re * re + im * im for re, im in zip(parts[::2], parts[1::2])]
        else:
            raise ValueError(f"Unexpected evaluation record: {line}")
    exponents = tuple(range(1, 11))
    if set(states) != set(product(exponents, range(4), (4, 5))) or set(rates) != set(exponents):
        raise ValueError("Incomplete or unexpected angle, spin or model in evaluator output")
    if precision is None:
        raise ValueError("The evaluator did not report its numerical precision")

    results = []
    for exponent in exponents:
        mg = rates[exponent]
        row = {"t_exponent": exponent, "madgraph_spin_sum": str(mg)}
        wide_rates = {}
        for model in (4, 5):
            standard, wide, feynman = [sum(states[exponent, spin, model][i] for spin in range(4))
                                       for i in range(3)]
            row[f"standard{model}_vs_mg"] = difference(standard, mg)
            row[f"wide{model}_vs_mg"] = difference(wide, mg)
            wide_rates[model] = wide
            if model == 4:
                row["independent_feynman_vs_mg"] = difference(feynman, mg)
        row["wide4_vs_wide5"] = difference(wide_rates[4], wide_rates[5])
        results.append(row)
    return precision, results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mg-library", required=True, type=Path)
    parser.add_argument("--param-card", required=True, type=Path)
    parser.add_argument("--models", type=Path, default=REPOSITORY / "models")
    parser.add_argument("--hepcat-root", type=Path, default=REPOSITORY)
    parser.add_argument("--hepcat-library", type=Path, help="optional prebuilt native HEPCAT library")
    parser.add_argument("--output", type=Path, default=REPOSITORY / "tests/results/qed-conditioning")
    args = parser.parse_args()
    library, card, models = args.mg_library.resolve(), args.param_card.resolve(), args.models.resolve()
    output = args.output.resolve()
    if output == SOURCE or SOURCE in output.parents:
        raise ValueError("Choose an output directory outside the benchmark sources")
    inputs = {f"amps{m}.mdl": digest(models / f"amps{m}.mdl") for m in (4, 5)}
    evaluate_mg = madgraph_evaluator(library, card)
    inputs.update(madgraph_library=digest(library), madgraph_parameter_card=digest(card))
    output.mkdir(exist_ok=True, parents=True)
    build = output / "build"
    subprocess.run(["cmake", "-S", SOURCE, "-B", build, "-DCMAKE_BUILD_TYPE=Release",
                    f"-DHEPCAT_ROOT={args.hepcat_root.resolve()}",
                    f"-DHEPCAT_LIBRARY={args.hepcat_library.resolve() if args.hepcat_library else ''}"],
                   check=True)
    subprocess.run(["cmake", "--build", build, "--target", "qed-conditioning", "--parallel", "2"], check=True)
    native = subprocess.check_output([build / "qed-conditioning", models], text=True)
    with localcontext() as ctx:
        ctx.prec = 75
        precision, result = compare(native, evaluate_mg)
    report = {"process": "e E A.+ A.+ A.+ (all incoming)", "mass_GeV": 1, "charge": "1/3",
              "sqrt_s_GeV": 10, "photon_energy_ratio_E4_over_E3": 2, "t": "tan(theta34/2)",
              "native_mantissa_bits": precision[0], "hepcat_requested_wide_bits": precision[1],
              "input_sha256": inputs, "points": result}
    (output / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    for row in result:
        print(f"t=10^-{row['t_exponent']}  physical={row['standard4_vs_mg']:.3g}  "
              f"spurious={row['standard5_vs_mg']:.3g}  wide spurious={row['wide5_vs_mg']:.3g}")
    # The native spurious-pole result is expected to lose accuracy near the final angle.
    good = all(max(r["standard4_vs_mg"], r["wide4_vs_mg"], r["wide5_vs_mg"],
                   r["independent_feynman_vs_mg"]) <= 1e-7 for r in result)
    if not good:
        print("An independent comparison exceeded 1e-7. Check the process and parameter card.", file=sys.stderr)
    return not good


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(f"QED conditioning benchmark failed: {error}")
