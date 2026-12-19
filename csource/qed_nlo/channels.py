"""Shared reaction conventions for HEPCAT's fixed-order numerical hosts."""
import math
import os
import statistics
from pathlib import Path

FOUR = {
    "aaeE": "pair-production", "eEaa": "annihilation", "eaea": "compton",
    "eeee": "moller", "eEeE": "bhabha", "aaaa": "light-by-light",
}
FIVE = ("eEaaa", "eaeaa", "aaeEa", "eeeea", "eEeEa", "eaeeE")
SIX = ("eEaaaa", "eaeaaa", "aaeEaa", "eeeeaa", "eEeEaa", "eaeeEa",
       "aaeeEE", "eEeeEE", "eeeeeE", "aaaaaa")

SEVEN = ("eEaaaaa", "eaeaaaa", "aaeEaaa", "eeeeaaa", "eEeEaaa", "eaeeEaa",
         "aaeeEEa", "eEeeEEa", "eeeeeEa", "eaeeeEE")


def code(legs):
    """Unambiguous on case-insensitive volumes."""
    return legs.translate(str.maketrans("eE", "mp"))


PROCESSES = {**FOUR, **{p: code(p) for p in FIVE + SIX + SEVEN}}
TERM_NAMES = {0: "born", 1: "inclusive-born-space", 2: "real-minus-subtraction",
              4: "born-plus-soft", 5: "finite-virtual"}
TERM_FIELDS = ("process", "term", "rate_pb", "error_pb", "cpu_s", "wall_s",
               "evaluations", "mass", "roots", "angle_cut", "profile", "inverse_alpha")


def kinematics(args, legs):
    n_in, n_out = (len(group) - group.count('a') for group in (legs[:2], legs[2:]))
    energy = args.roots or args.mass * (max(2.5, n_out + .5) if n_in + n_out else 1.)
    if energy <= args.mass * max(n_in, n_out):
        raise ValueError(f"Energy at or below threshold for {legs}")
    cut = getattr(args, 'angle_cut', getattr(args, 'cut', .8)) if n_in + n_out >= 4 else 1.
    return energy, cut


def options(parser):
    parser.add_argument("--process", nargs="+", choices=PROCESSES, default=list(FOUR))
    parser.add_argument("--terms", nargs="+", type=int, choices=TERM_NAMES,
                        help="Separate outputs in terms.tsv. 0 Born, 1 Born+soft+virtual, "
                             "2 real minus local subtraction, 4 Born+soft, 5 finite virtual.")
    parser.add_argument("--matrix-library", help="Reference provider only. Path may include {code} "
                        "for a, m and p denoting a photon, electron and positron.")


def modes(args, legs, defaults=(1, 2)):
    terms = getattr(args, 'terms', None)
    if legs.strip('a'):
        return tuple(terms or defaults)
    # The first nonzero pure-photon contribution is a loop square.
    if terms is None:
        return (1,)
    if any(mode not in (1, 5) for mode in terms):
        raise ValueError("Run pure-photon reactions separately with term 1 or 5.")
    return tuple(terms)


def set_matrix(args, legs):
    if getattr(args, 'matrix_library', None):
        path = Path(args.matrix_library.format(code=code(legs))).resolve(strict=True)
        os.environ['HEPCAT_NLO_MG'] = str(path)


def term_row(args, legs, mode, result, stats):
    return [legs, mode, *result, *stats, args.mass, *kinematics(args, legs),
            args.profile, args.inverse_alpha]

def combine_rates(samples, *, equal=False):
    """Combine independent signed integrals with their standard errors."""
    if not samples or not all(math.isfinite(x) and math.isfinite(e) and e>0
                              for x,e in samples):
        raise ValueError("Missing or invalid integration sample")
    if len(samples)==1:
        return samples[0]
    if equal:
        # A rare large weight can raise both the estimate and its error.
        # Give each independent grid the same weight at seven points.
        values,errors=zip(*samples)
        n=len(values)
        internal=math.hypot(*errors)/n
        spread=statistics.stdev(values)/math.sqrt(n)
        return statistics.mean(values),max(internal,spread)
    w=sum(1/e**2 for _,e in samples)
    return sum(x/e**2 for x,e in samples)/w,1/math.sqrt(w)
