#!/usr/bin/env python3
"""Compare audited, integrated QED cross sections. Run this after collecting each backend."""
import argparse
import csv
import hashlib
import re
from itertools import combinations
import json
from math import factorial, fsum, hypot, isfinite
from array import array
from pathlib import Path
from tempfile import NamedTemporaryFile

import calchep
import madgraph
import shared

ROOT = Path(__file__).resolve().parents[1] / "results/qed-mc"
FAMILIES = [(n, k) for n in range(4, 10) for k in range(1, n//2+1)]
RUNS = [(engine, model) for engine in ("CH", "MG") for model in ("native", "4", "5")]


def check_adapter(engine, model, n, k, directory, hashes):
    # Native references do not link either HEPCAT adapter.
    if model == "native":
        return
    adapters = Path(__file__).resolve().parents[2]/"source/internal/export"
    name = "calchep-spinas-runtime.hpp" if engine == "CH" else "madevent-runtime.py"
    source = (adapters/name).read_bytes()
    if hashlib.sha256(source).hexdigest() == hashes[name]:
        return
    # Earlier MG jobs predate the event-record array resize. It cannot
    # affect a process whose entire permutation group fits the original
    # 99-column table. Require an exact byte match for everything else.
    if engine == "MG" and factorial(n-2*k)*factorial(k-1)**2 <= 99:
        before = re.sub(rb"(?ms)^def size_event_permutations\(process\):.*?(?=^def patch_event_spins\()",
                        b"", source, count=1)
        before = before.replace(b"        size_event_permutations(process)\n", b"", 1)
        if hashlib.sha256(before).hexdigest() == hashes[name]:
            return
    raise ValueError(f"Stale {name} in {directory}")


def audit_saved(directory, job, model, engine, order):
    """Reconstruct an integral from the actual VEGAS or MadEvent output."""
    if engine == "CH":
        work = directory/"ch"/job.name/"results" if model == "native" else job/"build/results"
        if order is None:
            order = calchep.generated_order(directory/"projects"/job.name)
        record = calchep.report(work, order, model, "default", True, job.name)
        record["err_pb"] = record.pop("error_pb")
        record["log"] = str(Path(record["log"]).relative_to(directory))
    else:
        record = dict(zip(madgraph.COLUMNS, madgraph.audit(job, standard=True)))
        record["path"] = str(Path("mg")/record["path"])
    return record


def defaults(folder):
    """Only consider fresh, unchanged builds audited by example.py."""
    data, failures, old_grids = {}, [], []
    for path in sorted((folder/"defaults").glob("*/summary.json")):
        directory=path.parent
        n,k=map(int,directory.name.split("-")[:2])
        if (n,k) not in FAMILIES:
            raise ValueError(f"Invalid family {directory}")
        hashes=json.loads((directory/"adapters.json").read_text())
        for model,pair in json.loads(path.read_text()).items():
            job=directory/"mg"/f"{n}-{k}-{model}"
            for key,r in pair.items():
                engine={"calchep":"CH","madevent":"MG"}[key]
                item=(n,k,engine,model)
                if engine == "CH" and "error" not in r and r["grid"] != calchep.expected_grid(r["order"]):
                    old_grids.append((*item,r["grid"],r["pb"],r["err_pb"],str((directory/r["log"]).relative_to(folder))))
                    continue
                saved = r
                if "error" in saved:
                    failures.append((*item, saved["error"]))
                    # Early drivers also checked the unused adapter. If it
                    # changed, only a full audit of the raw output together
                    # with the relevant source check can recover a result.
                    if not saved["error"].startswith("adapter changed during integration: "):
                        continue
                if item in data or item[2:] not in RUNS:
                    raise ValueError(f"Unexpected or duplicate default run {item}")
                check_adapter(engine, model, n, k, directory, hashes)
                r = audit_saved(directory,job,model,engine,saved.get("order"))
                if "error" not in saved and any(r[key] != saved[key] for key in ("pb", "err_pb")):
                    raise ValueError(f"Saved and re-audited integrals differ for {job}")
                pb,err=r["pb"],r["err_pb"]
                if not all(0<x<float("inf") for x in (pb,err)):
                    raise ValueError(f"Invalid default measurement {item}")
                if engine=="CH":
                    source=directory/r["log"]
                    card=(source.parent/"default-session.dat").read_text()
                    project = directory/"projects"/f"{n}-{k}-{4 if model == 'native' else model}"
                    generated = (project/"calchep-session-defaults.dat").read_text()
                    if model == "native":
                        generated = calchep.native_card(generated, r["order"])
                    if (card != generated or "#Vegas_calls "+r["grid"] not in card or r["seed"]!="default"
                            or "#Random" in card or "#Parallelization" in card):
                        raise ValueError(f"Custom CalcHEP session {job}")
                    used = (source.parent/"session.dat").read_text()
                    if "#Kinematical_scheme" in generated:
                        def scheme(text):
                            return text.partition("#Kinematical_scheme")[2].partition("#")[0].split()
                        if not scheme(generated) or scheme(used) != scheme(generated):
                            raise ValueError(f"Unexpected CalcHEP phase-space map {job}")
                    elif r["grid"] == "100000x6 200000x6":
                        raise ValueError(f"Custom CalcHEP session {job}")
                    if r["order"][:2] != "eE" or sorted(r["order"][2:]) != sorted("eE"*(k-1)+"A"*(n-2*k)):
                        raise ValueError(f"Unexpected final state {job}")
                    calchep.verify_cuts(card, r["order"], require_aliases=True)
                    calchep.verify_cuts((source.parent/"session.dat").read_text(), r["order"], require_aliases=True)
                    seed,calls=r["seed"],r["calls"]
                else:
                    source=directory/r["path"]
                    card=(job/"run_card.dat").read_text()
                    if (not re.search(r"(?m)^ +0 +=[ ]*iseed\b",card)
                            or (model!="native" and n>4 and r["sde_strategy"]!=2)):
                        raise ValueError(f"Unexpected MadEvent settings {job}")
                    seed,calls=r["fortran_seed"],r["trials"]
                if not source.is_file() or calls<=0:
                    raise ValueError(f"Missing or empty default output {source}")
                data[item]=(pb,err,calls,seed,str(source.relative_to(folder)))
    write_csv(folder/"earlier-grids.csv","legs pairs engine model grid pb error_pb source",old_grids)
    retries = [r for r in failures if r[:4] in data]
    failures = [r for r in failures if r[:4] not in data]
    write_csv(folder/"prior-failures.csv","legs pairs engine model reason",retries)
    write_csv(folder/"failures.csv","legs pairs engine model reason",failures)
    return data,failures


def read_results(folder):
    history = []
    data = {}

    def record(engine, n, k, model, pb, err, calls, seed, source):
        key = (int(n), int(k), engine, model)
        if key[:2] not in FAMILIES or key[2:] not in RUNS:
            raise ValueError(f"Unexpected or duplicate run {key}")
        pb, err = float(pb), float(err)
        if not all(isfinite(x) and x > 0 for x in (pb, err)) or int(calls) <= 0:
            raise ValueError(f"Invalid measurement {key}")
        item = (pb, err, int(calls), seed, source)
        history.append([*key,*item])
        data[key] = item

    # Keep pilot runs available even after repeat integrations. Prefer the
    # explicitly scheduled rerun regardless of its agreement or precision.
    for sub in ("ch", "final/ch", "final/ch7", "final/confirmation"):
        ch = folder / sub / "results.json"
        if ch.exists():
            for tag, r in json.loads(ch.read_text()).items():
                n, k, model = tag.split("-")
                record("CH", n, k, model, r["pb"], r["error_pb"], r["calls"],
                       r.get("seed") or "default", sub+"/"+r["log"])
    for sub in ("mg","mg/extra","mg/refined","mg/weighted","mg/confirmation"):
        mg = folder / sub / "summary.tsv"
        if mg.exists():
            with mg.open() as source:
                for r in csv.DictReader(source, delimiter="\t"):
                    if (sub in ("mg/weighted","mg/confirmation") and r["model"]!="native"
                            and str(r["sde_strategy"]) != "2"):
                        raise ValueError("Expected MadEvent propagator weights")
                    record("MG", r["n"], r["k"], r["model"], r["pb"], r["err_pb"],
                           r["trials"], r["seed"], sub+"/"+r["path"])
    write_csv(folder/"runs.csv","legs pairs engine model pb error_pb calls seed source",history)
    return data


def repeat_runs(folder, data):
    root = folder/"repeats"
    if not (root/"defaults").is_dir():
        return []
    repeats, failures = defaults(root)
    if not repeats and not failures:
        return []
    result = ["", "## Repeat integrations", "",
              "A second, fresh export uses the same settings. The first measurement stays "
              "in the main table. These repeats do not increase the coverage count.", "",
              "| Legs | k | Engine | Model | First (pb) | Repeat (pb) |",
              "|---:|---:|:---|:---|---:|---:|"]
    for key, value in repeats.items():
        n, k, engine, model = key
        first = data[key]
        result.append(f"| {n} | {k} | {engine} | {model} | {first[0]:.8g} ± {first[1]:.3g} "
                      f"| [{value[0]:.8g} ± {value[1]:.3g}](repeats/{value[4]}) |")
    if failures:
        result += ["", "See the [repeat failures](repeats/failures.csv)."]
    return result


def unfinished(folder):
    """Show interrupted batch jobs separately. Never promote a partial channel sum."""
    rows = []
    for logfile in sorted((folder/"defaults").glob("*.log")):
        lines = logfile.read_text().splitlines()
        if not lines or "incomplete at time limit" not in lines[-1]:
            continue
        launch = re.compile(r"([4-9]-[1-4]-(?:native|4|5)) (madevent|calchep)")
        start = next(filter(None, map(launch.fullmatch, reversed(lines))), None)
        if not start:
            continue
        name, engine = start.groups()
        job = logfile.with_suffix("")/"mg"/name
        stage = "Build"
        if engine == "madevent" and (job/"survey.log").exists():
            stage = "Built, survey incomplete"
            symfiles = list(job.glob("**/SubProcesses/P*/symfact.dat"))
            active = [f.parent/f"G{ch}"/"results.dat" for f in symfiles
                      for line in f.read_text().splitlines() if line.strip()
                      for ch, count in [line.split()] if int(count)>0]
            if active:
                stage += f" ({sum(f.is_file() for f in active)} of {len(active)} channel files)"
        elif engine == "calchep" and (job/"vegas.log").exists():
            stage = "Built, VEGAS incomplete"
        rows.append(f"| [{logfile.stem}]({logfile.relative_to(folder)}) | {name} | {engine} | {stage} |")
    if not rows:
        return []
    return ["", "## Runs that reached their time limit", "",
            "No partial integral contributes to the comparisons. An earlier failed or stopped build "
            "stays in the failure log even when a fresh build succeeded and reached the integration stage.", "",
            "| Run log | Legs, pairs, model | Generator | Stage |",
            "|:---|:---|:---|:---|", *rows]


def paired_exports(folder):
    """Use the raw output of the generated static library on the common sample."""
    records = []
    for file in sorted((folder/"paired-exports").glob("*-*-*.bin")):
        n, k, model = file.stem.split("-")
        sample, = (folder/"shared").glob(f"{n}-{k}-*-*")
        trials = int(sample.name.split("-")[2])
        weights = array("d", (sample/"weights.bin").read_bytes())
        def weighted(path):
            values = array("d", path.read_bytes())
            if len(values) != len(weights) or not 0 < len(values) <= trials:
                raise ValueError(f"Incomplete shared run {path}")
            xs = [w*x for w,x in zip(weights,values)]
            if not all(isfinite(x) and x>0 for x in xs):
                raise ValueError(f"Nonphysical contribution in {path}")
            return xs
        xs = weighted(file)
        pb, err = shared.stats(xs, trials)
        row = [file.stem, f"{len(weights)} / {trials}", f"{pb:.6g} ± {err:.2g}"]
        for key in ("mg", "ch", model):
            ref = sample/(key+".bin")
            if not ref.is_file():
                row.append("·")
                continue
            ys = weighted(ref)
            row.append(f"{fsum(x-y for x,y in zip(xs,ys))/fsum(ys):+.3g}")
        records.append("| "+" | ".join(row)+" |")
    if not records:
        return []
    return ["", "## Generated SPINAS libraries on the same sample", "",
            "These additional integrals call amp2() in the compiled library exported by HEPCAT. "
            "Each difference is the signed relative change from the indicated reference, using "
            "identical momenta and weights. This checks the generated arithmetic independently "
            "of the integration driver. Coverage still requires the corresponding VEGAS or MadEvent run.", "",
            "| Legs, pairs, model | Accepted / drawn | Export (pb) | vs MG | vs CH | vs catalog |",
            "|:---|---:|---:|---:|---:|---:|", *records]


def supplementary(folder):
    result = []
    for label, subdir, detail in (
        ("C++", "reader", "The distributed C++ example constructed the amplitudes."),
        ("Mathematica", "wolfram", "The notebook workflow retrieved the model 4 amplitudes.")):
        example = folder/subdir/"summary.json"
        if not example.is_file():
            continue
        summary=json.loads(example.read_text())
        result += ["", f"## {label} example", "",
                   detail+" The Readable export included all eight three-photon helicities. "
                   "Both integrations used the generated cards.", ""]
        for engine,name in (("calchep","CalcHEP"), ("madevent","MadEvent")):
            r=summary[engine]
            result.append(f"* {name} gave {r['pb']:.7g} ± {r['err_pb']:.3g} pb.")
    if (folder/"two_body.log").is_file():
        result += ["", "## Two-body angular check", "",
                   "Direct quadrature in the accepted polar angle is independent of VEGAS. "
                   "The native matrix elements and the two catalog models agree to the digits shown. "
                   "These integrals are a diagnostic only.", ""]
        import ast
        for line in (folder/"two_body.log").read_text().splitlines():
            if line.startswith(("4-1 {","4-2 {")):
                tag, estimates=line.split(" ",1)
                values=ast.literal_eval(estimates)
                if set(values)!={"ch","mg","4","5"} or any(
                        abs(x-values["mg"])>1.e-9*values["mg"] for x in values.values()):
                    raise ValueError(f"Disagreement in {tag} angular quadrature")
                name="Two photons" if tag=="4-1" else "Electron and positron"
                result.append(f"* {name} gave {values['mg']:.8g} pb.")
        if (folder/"first-two-body/4-2/summary.json").is_file():
            result += ["", "The previous four-iteration two-body setting sometimes missed "
                       "the variation at the rapidity cut and gave a misleadingly small error. "
                       "[Earlier scattering run](first-two-body/4-2/summary.json)."]
    samples = []
    for path in sorted((folder/"shared").glob("*-*-*-*/summary.csv")):
        with path.open() as lines:
            r, = csv.DictReader(lines)
        if not all(isfinite(float(x)) for x in r.values()):
            raise ValueError(f"Bad shared sample {path}")
        samples.append(r)
    if not samples:
        return result
    fields = list(dict.fromkeys(key for row in samples for key in row))
    write_csv(folder/"shared.csv"," ".join(fields), ([r.get(k,"") for k in fields] for r in samples))
    result += ["", "## Separate common-sample integrals", "",
               "A separate phase-space sampler applies the same cuts and weights to the stored amplitudes "
               "and to independent standalone MadGraph and, when available, CalcHEP matrix elements. "
               "Each difference is (integral − MadGraph) / MadGraph. This isolates the effect of the "
               "matrix element. It cannot check generator setup or independent integration convergence. "
               "The effective count is the square of the sum of weights divided by the sum of their squares. "
               "Small effective counts make the absolute rates especially uncertain.", "",
               "| Legs | k | Accepted / trials | Effective | MG (pb) | Model 4 diff. | Model 5 diff. | CH diff. |",
               "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in samples:
        cells = [r["legs"],r["pairs"],r["accepted"]+" / "+r["trials"],f"{float(r['eff_events']):.1f}",
                 f"{float(r['mg_pb']):.5g} ± {float(r['mg_error_pb']):.2g}"]
        for model in ("model4","model5","ch"):
            x = r.get(model+"_relative_difference")
            cells.append(f"{float(x):+.3g}" if x else "·")
        result.append("| "+" | ".join(cells)+" |")
    result += ["","[Shared estimates, paired errors, seeds and largest pointwise discrepancies](shared.csv)."]
    return result + paired_exports(folder)


def write_csv(path, fields, rows):
    with NamedTemporaryFile("w", newline="",dir=path.parent,delete=False) as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)
    Path(out.name).replace(path)


def compare(folder, precision, sigma, diagnostic=False):
    if diagnostic:
        data, failures = read_results(folder), []
        dest = folder/"diagnostics"
        dest.mkdir(exist_ok=True)
    else:
        data, failures = defaults(folder)
        dest = folder
    rows, tests = [], []
    text = [
        "# Integrated QED cross sections", "",
        "Unpolarized electron and positron beams at 500 GeV each. Electron mass 0.0005 GeV, "
        "electric charge 0.31333 (0.3133300031 from MadGraph’s rounded inverse coupling). Each final particle has pT ≥ 10 GeV and |y| ≤ 2.5. "
        "Each pair has ΔR ≥ 0.4 in rapidity and azimuth.", "",
        "The final state contains k − 1 electron–positron pairs and g photons. "
        "CH is CalcHEP VEGAS and MG is MadEvent. Native uses each program’s own amplitudes. "
        "Columns 4 and 5 use the corresponding HEPCAT model through SPINAS.", "",
        "Values are in pb with the integration error reported by each program. "
        "Only completed measurements are listed. Missing entries have no accepted result.", "",
        "| Legs | k | g | Integrator | Native | Model 4 | Model 5 |",
        "|---:|---:|---:|:---|---:|---:|---:|"
    ]
    if diagnostic:
        text[0] = "# Diagnostic integrations"
        text[2:2] = ["These are separate investigations of convergence and software changes. "
                     "The most recent scheduled series has priority. Some runs use other seeds, "
                     "grids or earlier adapters. See [all diagnostic runs](../runs.csv).", ""]
    else:
        text[2:2] = ["**Fresh exports with unchanged integration cards.** The generated "
                     "CalcHEP session requests three warmup iterations of 20,000 calls and "
                     "24 production iterations of 100,000 calls for two outgoing particles. "
                     "With both photons and charged pairs in the final state, six-leg sessions use "
                     "10 × 20,000 warmup and 6 × 100,000 production calls. At seven to nine legs "
                     "they sample photon momenta first, with 6 × 100,000 warmup and 6 × 200,000 production calls. "
                     "Other multibody sessions use 3 × 20,000 and 4 × 150,000. "
                     "[Superseded grids](earlier-grids.csv) are excluded. VEGAS rounds actual "
                     "counts to its grid. MadEvent runs the example command "
                     "`survey matched --accuracy=0.01 --points=5000 -f`. "
                     "Each program chooses its default random seed. The two native references "
                     "use the matching pure QED process, masses, charge and acceptance. "
                     "Native CalcHEP uses its own squared matrix element with the same cut card and "
                     "an independent implementation of the rapidity separation for massive pairs. "
                     "Native MadGraph uses its own matrix element and default cuts for these beams. "
                     "A separate [diagnostic report](diagnostics/report.md) records earlier "
                     "grids and repeat samples.", ""]
    status = []
    for n, k in FAMILIES:
        g = n - 2*k
        present = {}
        for engine in ("CH", "MG"):
            cells = []
            for model in ("native", "4", "5"):
                key = n, k, engine, model
                if key not in data:
                    cells.append("·")
                    continue
                pb, err, calls, seed, path = data[key]
                rows.append([n,k,g,engine,model,pb,err,100*err/pb,calls,seed,path])
                present[engine, model] = data[key]
                cells.append(f"{pb:.8g} ± {err:.3g}")
            if any(x != "·" for x in cells):
                text.append(f"| {n} | {k} | {g} | {engine} | " + " | ".join(cells) + " |")
        worst = 0
        limited = any(r[1]/r[0] > precision for r in present.values())
        for a, b in combinations(present, 2):
            x, dx, _, sx, _ = present[a]
            y, dy, _, sy, _ = present[b]
            shared = a[0] == b[0] and str(sx) == str(sy) and sx != "default"
            diff = abs(x-y)
            scale = hypot(dx, dy)
            z = diff/scale
            worst = max(worst, z)
            tests.append([n,k,g,*a,*b,x,y,diff,scale,z,shared,
                          "review" if z > sigma else
                          "low statistics" if max(dx/x, dy/y)>precision else "within tolerance"])
        flags = []
        if any(r[:2]==(n,k) for r in failures):
            flags.append("failure recorded")
        if len(present) != len(RUNS):
            flags.append("incomplete" if present else "pending")
        if worst > sigma:
            flags.append("review")
        if limited:
            flags.append("low statistics")
        status.append((n,k,g,len(present),f"{worst:.2f}" if len(present)>1 else "·",
                       ", ".join(flags) or "consistent"))
    write_csv(dest/"rates.csv", "legs pairs photons engine model pb error_pb percent calls seed source", rows)
    write_csv(dest/"comparisons.csv",
              "legs pairs photons engine_a model_a engine_b model_b pb_a pb_b difference_pb "
              "quadrature_pb ratio same_explicit_seed status", tests)
    if not diagnostic:
        coverage = []
        for engine, label in (("CH", "CalcHEP"), ("MG", "MadEvent")):
            complete, reviewed, largest = 0, 0, 0.
            for n,k in FAMILIES:
                native = data.get((n,k,engine,"native"))
                if not native:
                    continue
                for model in ("4", "5"):
                    value = data.get((n,k,engine,model))
                    if not value:
                        continue
                    ratio = abs(value[0]-native[0])/hypot(value[1],native[1])
                    largest = max(largest,ratio)
                    complete += 1
                    if ratio > sigma or max(value[1]/value[0],native[1]/native[0]) > precision:
                        reviewed += 1
            largest_text = f"{largest:.2f}" if complete else "·"
            coverage.append(f"| {label} | {complete} / {2*len(FAMILIES)} | {reviewed} | {largest_text} |")
        passed = sum(row[-1]=="consistent" for row in status)
        text[2:2] = [f"**{passed} of {len(FAMILIES)} families have all six integrations and meet the screening criteria.** "
                     "Each comparison below requires a HEPCAT export and its own native reference. "
                     "The last column gives the largest difference in units of the two integration errors "
                     "added in quadrature. The shared-sample study and reader examples are listed separately.", "",
                     "| Generator | Completed comparisons | Flagged for review | Largest ratio |",
                     "|:---|---:|---:|---:|", *coverage, ""]
        text += ["", "## Each export against its own native generator", "",
                 "Each entry is the absolute difference divided by the two reported errors "
                 "added in quadrature. A dot means at least one integral is missing.", "",
                 "| Legs | k | g | CH 4 | CH 5 | MG 4 | MG 5 |",
                 "|---:|---:|---:|---:|---:|---:|---:|"]
        for n,k in FAMILIES:
            scores=[]
            for engine in ("CH","MG"):
                native=data.get((n,k,engine,"native"))
                for model in ("4","5"):
                    measured=data.get((n,k,engine,model))
                    scores.append(f"{abs(measured[0]-native[0])/hypot(measured[1],native[1]):.2f}"
                                  if native and measured else "·")
            if scores!=["·"]*4:
                text.append(f"| {n} | {k} | {n-2*k} | "+" | ".join(scores)+" |")
    text += ["", "## Coverage and agreement", "",
             "For each family, the diagnostic is the largest absolute difference between any "
             "two available integrals divided by their errors added in quadrature. "
             "Correlated samples preclude interpreting this ratio as a significance. "
             "Shared seeds can correlate the errors, and an undersampled peak can make a Monte Carlo error unreliable. "
             f"A ratio above {sigma:g} prompts review. Relative errors above {100*precision:g}% are flagged separately. "
             "A family needs all six results to be marked consistent.", "",
             "| Legs | k | g | Runs out of 6 | Max ratio | Status |", "|---:|---:|---:|---:|---:|:---|"]
    text.extend("| " + " | ".join(map(str, row)) + " |" for row in status)
    text += ["", "See [rates.csv](rates.csv) for inputs and [comparisons.csv](comparisons.csv) for individual comparisons."]
    if failures:
        text += ["","See [failed runs](failures.csv) for execution or audit failures."]
    if not diagnostic and len((folder/"prior-failures.csv").read_text().splitlines()) > 1:
        text += ["","[Earlier failures followed by an audited result](prior-failures.csv)."]
    if not diagnostic:
        text += unfinished(folder) + repeat_runs(folder, data) + supplementary(folder)
    report=dest/"report.md"
    with NamedTemporaryFile("w",dir=dest,delete=False) as tmp:
        tmp.write("\n".join(text)+"\n")
    Path(tmp.name).replace(report)
    print(f"{len(data)} of {len(FAMILIES)*len(RUNS)} integrals collected")
    for row in status:
        if row[3]:
            print(*row)
    return all(row[-1] == "consistent" for row in status)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=ROOT)
    p.add_argument("--max-relative-error", type=float, default=.05)
    p.add_argument("--max-ratio", type=float, default=3.)
    p.add_argument("--require-complete", action="store_true")
    a = p.parse_args()
    if not a.root.is_dir() or not (0 < a.max_relative_error < 1 and 0 < a.max_ratio < float("inf")):
        p.error("invalid results directory or tolerances")
    print("Diagnostic runs")
    compare(a.root, a.max_relative_error, a.max_ratio, diagnostic=True)
    print("Unchanged default runs")
    passed = compare(a.root, a.max_relative_error, a.max_ratio)
    if a.require_complete and not passed:
        raise SystemExit(1)
