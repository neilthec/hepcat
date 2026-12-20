"""Independent counting check using two extra labelled leaves of an open tree."""

from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys


# Physical species only. Keep both charges, but sum the two photon or
# gluon helicities on the same internal link. These are the SM tree inputs
# with diagonal CKM and the local four-point products after tree sewing.
UP = ("u", "c", "t")
DOWN = ("d", "s", "b")
NU = ("ne", "nm", "nl")
LEPTON = ("e", "m", "l")
QUARK = UP + DOWN
CHARGED = QUARK + LEPTON
FERMION = CHARGED + NU


def bar(a):
    if a in ("W+", "W-"):
        return "W-" if a == "W+" else "W+"
    if a in ("A", "Z", "h", "G"):
        return a
    return a[0].swapcase() + a[1:]


def species():
    yield from ("A", "Z", "h", "G", "W+", "W-")
    for a in FERMION:
        yield a
        yield bar(a)


def products():
    for f in FERMION:
        yield f, bar(f), "Z"
    for f in CHARGED:
        for b in ("A", "h"):
            yield f, bar(f), b
    for f in QUARK:
        yield f, bar(f), "G"
    for u, d in zip(UP + NU, DOWN + LEPTON):
        yield d, bar(u), "W+"
        yield u, bar(d), "W-"
    for b in ("A", "Z", "h"):
        yield "W+", "W-", b
    yield "h", "Z", "Z"
    yield "h", "h", "h"
    yield "G", "G", "G"
    for legs in ("W+ W- A A", "W+ W- A Z", "W+ W- Z Z", "W+ W+ W- W-",
                 "W+ W- h h", "Z Z h h", "G G G G", "h h h h"):
        yield tuple(legs.split())


def rules():
    # Any leg can face the parent of an open tree. Its conjugate is
    # the species passed to that parent. Equal slots are interchangeable.
    out = defaultdict(set)
    for v in products():
        for i, a in enumerate(v):
            children = tuple(sorted(v[:i] + v[i+1:]))
            out[children].add(bar(a))
    return out


def partitions(items, n):
    """Unordered partitions into n nonempty groups, by first label."""
    if n == 1:
        if items:
            yield (items,)
    elif len(items) >= n:
        for rest in partitions(items[1:], n-1):
            yield ((items[0],),) + rest
        for rest in partitions(items[1:], n):
            for i in range(n):
                yield ((items[0],) + rest[i],) + rest[:i] + rest[i+1:]


def inventory(process, links=False):
    """Count all labelled configurations before numerator or color cancellations."""
    helicity = {"A.+": "A", "A.-": "A", "G.+": "G", "G.-": "G"}
    labels = tuple(helicity.get(leg, leg) for leg in process.split())
    if not labels or not set(labels) <= set(species()):
        raise ValueError("Unknown species or missing input")
    join = rules()

    @lru_cache(None)
    def trees(items):
        if len(items) == 1:
            return Counter({labels[items[0]]: 1})
        counts = Counter()
        for n in (2, 3):
            for groups in partitions(items, n):
                for choice in product(*(trees(g).items() for g in groups)):
                    names = tuple(sorted(a for a, _ in choice))
                    for parent in join.get(names, ()):
                        ways = 1
                        for _, count in choice:
                            ways *= count
                        counts[parent] += ways
        return counts

    # Label -1 marks the extra leaf. Its path to the root becomes the
    # unique closed path when we join these two ends. Count ordinary
    # rooted subtrees along it with multiplicities, before contraction.
    @lru_cache(None)
    def marked(items, start):
        if items == (-1,):
            return Counter({((start,), 0, False): 1})
        counts = Counter()
        for n in (2, 3):
            for trunk, *others in partitions(items, n):
                if -1 not in trunk:
                    raise AssertionError("The marked label must come first")
                for choice in product(*(trees(g).items() for g in others)):
                    children = tuple(a for a, _ in choice)
                    ways = 1
                    for _, count in choice:
                        ways *= count
                    single = any(len(g) == 1 for g in others)
                    for (path, branches, leaf), count in marked(trunk, start).items():
                        names = tuple(sorted((path[-1],) + children))
                        for parent in join.get(names, ()):
                            key = path + (parent,), branches + n-1, leaf or single
                            counts[key] += count*ways
        return counts

    opened = Counter()
    for start in species():
        for (path, branches, single), ways in marked(tuple(range(-1, len(labels))), start).items():
            if path[-1] != start:
                continue
            if len(labels) > 1 and branches == 1:
                continue  # one-point attachment canceled by the vacuum condition
            if len(labels) > 2 and branches == 2 and single:
                continue  # external leg self-energy
            k = len(path)-1
            half = (k == 1 and start == bar(start)) or (k == 2 and path[1] == bar(start))
            closed = all(a.lower() in FERMION for a in path)
            # Give the physical species of each link in optional diagnostics.
            # Collapse conjugates only after checking the two orientations.
            family = tuple(sorted(min(a, bar(a)) for a in path[:-1]))
            opened[k, half, closed, family] += ways
        marked.cache_clear()

    # A labelled k-cycle has k cuts and two traversals per cut. Reversal
    # becomes identical only for a self-conjugate self-link or equal
    # parallel links. Such products have symmetry factor 1/2.
    counts = defaultdict(Counter)
    for (k, half, closed, family), ways in opened.items():
        count, remainder = divmod(ways, k if half else 2*k)
        if remainder:
            raise AssertionError((process, k, half, closed, ways))
        bin_key = (k, family) if links else k
        counts[bin_key]["configurations"] += count
        counts[bin_key]["half_weight"] += count*half
        counts[bin_key]["closed_fermion"] += count*closed
    return counts


CASES = [
    "h", "e E", "A.+ A.-", "A.+ Z", "Z Z", "W+ W-", "h h", "G.+ G.-",
    "e E A.+", "h A.+ A.-", "W+ W- h", "h Z A.+", "u D W-",
    "e E A.+ A.-", "e E E e", "G.+ G.- G.+ G.-", "u G.+ U G.-",
    "W+ W- Z h", "h h h h", "W+ W+ W- W-",
    "u D W- A.+ G.-", "e E A.+ A.- A.+", "h h h h h h",
    "u U d D G.+ A.-", "e E ne Ne", "u U d D e E",
    "e E A.+ A.- Z h h", "u U G.+ G.- G.+ G.- A.+ A.-",
]


def rows(cases, links=False):
    extra = ["links"] if links else []
    yield ["process", "length", *extra, "configurations", "half_weight", "closed_fermion"]
    for process in cases:
        for key, count in sorted(inventory(process, links).items()):
            if links:
                k, family = key
                extra = [" ".join(family)]
            else:
                k = key
            yield [process, k, *extra, count["configurations"], count["half_weight"],
                   count["closed_fermion"]]


def check():
    # Check some counts without the tree recursion. A closed triangle
    # with h,A,A has 9 fermions and W in both orientations. A length-six
    # pure h cycle has another two neutral species, Z and h, up to reversal.
    for legs, k, expected in [("h", 1, (12, 2, 9)),
                              ("h A.+ A.-", 2, (1, 0, 0)),
                              ("h A.+ A.-", 3, (20, 0, 18)),
                              ("h h h h h h", 6, (1320, 0, 1080))]:
        count = inventory(legs)[k]
        if (count["configurations"], count["half_weight"], count["closed_fermion"]) != expected:
            raise AssertionError((legs, k, expected, count))
    if inventory("ne Ne h") != inventory("h Ne ne") or inventory("W+ h h"):
        raise AssertionError("Violation of label invariance or electric charge")
    with Path(__file__).with_name("counts.csv").open() as f:
        actual = list(csv.reader(f))
    expected = [list(map(str, r)) for r in rows(CASES)]
    if actual != expected:
        raise SystemExit("Loop counts differ from counts.csv")
    print(f"Verified {len(CASES)} labelled SM processes and {len(expected)-1} rows")


if __name__ == "__main__":
    if sys.argv[1:] == ["--check"]:
        check()
    else:
        links = sys.argv[1:2] == ["--links"]
        cases = sys.argv[2:] if links else sys.argv[1:]
        csv.writer(sys.stdout, lineterminator="\n").writerows(rows(cases or CASES, links))
