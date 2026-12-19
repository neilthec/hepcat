#!/usr/bin/env python3
"""Integrate one exported QED family with CalcHEP's own n_calchep and VEGAS.

Example: python3 tests/qed-mc/calchep.py 5-2 --grid '10000x5 50000x6'
Use --reuse --tag NAME for repeated runs of the same build, and --collect
to recheck the saved session logs. To evaluate native CalcHEP on the same
points as shared.py, supply --shared-events DIR and optionally a previously
generated --native-library. These rates have no flux or phase-space weight.
"""
import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
MC = ROOT / "tests/results/qed-mc"
ENGINES = ("native", "4", "5")

# Independently implement the Udr observables requested in the session card.
# CalcHEP's J observable uses pseudorapidity, which is exact for photons.
OBSERVABLE = r"""
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static double distance(double *a, double *b){
    if(a[0]<=fabs(a[3])||b[0]<=fabs(b[3]))return 0;
    double y=atanh(a[3]/a[0])-atanh(b[3]/b[0]);
    double phi=atan2(a[1]*b[2]-b[1]*a[2],a[1]*b[1]+a[2]*b[2]);
    return hypot(y,phi);
}

double usrfun(char* variable, int nin, int nout, double* p, char** names, int* pdgs){
    int i,j;
    if(sscanf(variable,"dr%d_%d",&i,&j)==2 && i>nin && i<j && j<=nin+nout)
        return distance(p+4*(i-1),p+4*(j-1));
    int ll=!strcmp(variable,"dr(l,l)");
    int al=!strcmp(variable,"dr(a,l)") || !strcmp(variable,"dr(l,a)");
    if(!ll && !al) exit(54);
    double result=INFINITY;
    for(i=nin;i<nin+nout;++i) for(j=i+1;j<nin+nout;++j){
        int a=abs(pdgs[i]), b=abs(pdgs[j]);
        if((ll && a==11 && b==11) || (al && ((a==11 && b==22) || (a==22 && b==11))))
            result=fmin(result,distance(p+4*i,p+4*j));
    }
    if(!isfinite(result)) exit(54);
    return result;
}
"""

# Large native processes can reuse an existing, independently generated
# CalcHEP squared-matrix-element library. Only its ABI suffix changes.
LOADER = r"""
#include <stdio.h>
#include <dlfcn.h>
#include "num_out.h"
CalcHEP_interface interface_ext;
CalcHEP_interface *PtrInterface_ext=&interface_ext;
__attribute__((constructor)) static void load_process(void){
    void *h=dlopen(SOURCE,RTLD_NOW|RTLD_LOCAL);
    if(!h){fprintf(stderr,"%s\n",dlerror());exit(1);}
    CalcHEP_interface *m=dlsym(h,"interface_ext");
    if(!m) m=dlsym(h,"interface_hepcat_validation_u");
    if(!m){fprintf(stderr,"%s\n",dlerror());exit(1);}
    interface_ext=*m;
    if(getenv("PROBE")){
        for(int i=1;i<=m->nin+m->nout;i++)printf("%s",m->pinf(1,i,0,0));
        printf("\n");exit(0);
    }
}
"""


def native_model(dst):
    """Write the matched compact QED model as fixed-width CalcHEP tables."""
    src = ROOT / "models/reference/calchep"
    shutil.copyfile(src / "lgrng2.mdl", dst / "lgrng1.mdl")
    for base, heading in (("vars", "Variables"), ("func", "Constraints"), ("prtcls", "Particles")):
        lines = (src / (base + "2.mdl")).read_text().splitlines()
        rows = [[s.strip() for s in line.split("|")] for line in lines if "|" in line]
        widths = [max(map(len, col)) + 1 for col in zip(*rows)]
        fixed = [lines[0], heading]
        for row in rows:
            if len(row) != len(widths):
                raise ValueError("Malformed model table " + base)
            fixed.append("".join(s.ljust(w)+"|" for s, w in zip(row, widths)))
        (dst / (base + "1.mdl")).write_text("\n".join(fixed)+"\n")
    (dst / "extlib1.mdl").write_text("HEPCAT validation model\nLibraries\nExternal libraries and function prototypes |\n")


def native_order(exe):
    service = exe.with_name("service.c")
    if service.exists():
        names = re.search(r'static char \*names.*?\{\s*\{(.*?)\}', service.read_text(), re.S)
        return "".join(re.findall(r'"(\w+)"', names[1]))
    if not exe.with_name("loader.c").is_file() and not exe.with_name("native-order").is_file():
        raise ValueError("Cannot determine the particle order of this native executable")
    return subprocess.check_output([exe], env=dict(os.environ, PROBE="1"), text=True).strip()


def native_build(ch, folder, legs, library):
    for name in ("models", "safe", "tmp", "results"):
        (folder / name).mkdir(parents=True)
    native_model(folder / "models")
    out = folder / "results"
    if library:
        (out / "loader.c").write_text(LOADER)
    else:
        proc = "e,E->" + ",".join(legs[2:])
        with (folder / "generation.log").open("w") as log:
            subprocess.run([ch / "bin/s_calchep", "-blind", "{{"+proc+"{{[{[{{0"],
                           cwd=folder, check=True, stdout=log, stderr=subprocess.STDOUT)
    subprocess.run([ch / "bin/make_VandP", "../models", "1", "6"], cwd=out, check=True)
    (out / "observable.c").write_text(OBSERVABLE)
    libs = "n_calchep.o num_c.a sqme_aux.so lhapdf.so dynamic_me.a servNoX11.a serv.a libSLHAplus.a dummy.a ntools.a"
    cmd = ["cc", "-I"+str(ch / "include"), "-O1", "-o", "n_calchep"]
    if library:
        cmd.append('-DSOURCE="'+str(library)+'"')
    cmd += sorted(out.glob("*.c")) + [ch / "include/VandPgate.c"]
    cmd += [ch / "lib" / name for name in libs.split()] + ["-ldl", "-lm", "-lpthread"]
    subprocess.run(cmd, cwd=out, check=True)
    exe = out / "n_calchep"
    return exe, native_order(exe)


def generated_order(project):
    return "".join(re.findall(r'c\.legs\.push_back\(\{"(\w+)"', (project / "calchep-model.inc").read_text()))


def expected_grid(order):
    if len(order) == 4:
        return "20000x3 100000x24"
    if 7 <= len(order) <= 9 and "e" in order[2:] and "A" in order[2:]:
        return "100000x6 200000x6"
    if len(order) >= 6 and "e" in order[2:] and "A" in order[2:]:
        return "20000x10 100000x6"
    return "20000x3 150000x4"


def verify_cuts(card, order, *, require_aliases=False):
    if require_aliases:
        block = card.partition("#Composites")[2].partition("====")[0]
        for name, expected in (("a", {"A"}), ("l", {"e", "E"})):
            rows = re.findall(r"(?m)^[ \t]*"+name+r"[ \t]*\|([^|]*)\|", block)
            if len(rows) != 1 or {x.strip() for x in rows[0].split(",")} != expected:
                raise ValueError("Wrong QED composite "+name)
    if order[:2] != "eE":
        raise ValueError("Wrong beams")
    for key, expectation in (("inP1", 500), ("inP2", 500)):
        value = re.search(r'\b'+key+r'\s*=\s*([\d.E+\-]+)', card)
        if not value or not math.isclose(float(value[1]), expectation, rel_tol=1e-10):
            raise ValueError("Wrong beam momentum")
    for key in ("StrFun1", "StrFun2"):
        if not re.search(key+r'\s*=\s*"OFF"', card):
            raise ValueError("Structure functions must be off")
    rows = card.split("#Cuts", 1)[1].split("====", 1)[0].splitlines()
    cuts = {}
    for line in rows:
        if line.lstrip().startswith("|"):
            fields = [value.strip() for value in line.split("|")]
            if fields[1] in cuts or (require_aliases and re.match(r"Udr[0-9]", fields[1])):
                raise ValueError("Duplicate or indexed default cut "+fields[1])
            cuts[fields[1]] = tuple(map(float, filter(None, fields[2:])))
    expect = {}
    for particle, alias in (("A","a"), ("e","l")):
        if particle in order[2:]:
            expect["T("+alias+")"] = (10.0,)
            expect["Y("+alias+")"] = (-2.5,2.5)
    named = any(name.startswith("Udr(") for name in cuts)
    for i,j in itertools.combinations(range(3, len(order)+1),2):
        photon_count = (order[i-1] + order[j-1]).count("A")
        if photon_count == 2:
            key = "J(a,a)"
        elif named:
            key = "Udr(l,l)" if photon_count == 0 else ("Udr(l,a)" if "Udr(l,a)" in cuts else "Udr(a,l)")
        else:
            key = f"Udr{i}_{j}"
        expect[key] = (0.4,)
    if cuts != expect:
        raise ValueError(f"Cuts differ for {order}: {cuts} vs {expect}")


def sampling_order(card, order, sequence=None):
    """Assign the same physical sampling coordinates in native CalcHEP leg order."""
    if sequence is None:
        sequence = "A"*order[2:].count("A") + "eE"*order[2:].count("e")
    if sorted(sequence) != sorted(order[2:]) or len(order) > 9:
        raise ValueError(f"Cannot map {sequence} to {order}")
    card = re.sub(r"(?ms)^#Kinematical_scheme\s.*?(?=^#)", "", card)
    remaining = [None, None]+list(order[2:])
    indices = []
    for particle in sequence:
        j = remaining.index(particle)
        remaining[j] = None
        indices.append(j+1)
    parent = "12"
    extra = "#Kinematical_scheme\n"
    while len(indices) > 1:
        j = indices.pop(0)
        rest = "".join(map(str, sorted(indices)))
        extra += f"{parent} -> {j} , {rest}\n"
        parent = rest
    return card.replace("#END", extra+"\n#END")


def native_card(card, order):
    if "#Kinematical_scheme" in card:
        return sampling_order(card, order)
    return card


def session(project, order, grid, seed, scheme):
    exported = generated_order(project)
    if sorted(order[2:]) != sorted(exported[2:]):
        raise ValueError(f"Wrong final state {order} vs {exported}")
    card = (project / "calchep-session-defaults.dat").read_text()
    verify_cuts(card, exported)
    # Native CalcHEP sorts the outgoing legs. Translate all indexed cuts.
    remaining = list(order)
    remap = {}
    for i, particle in enumerate(exported, 1):
        j = remaining.index(particle)
        remaining[j] = None
        remap[i] = j+1

    def relabel(m):
        a,b = sorted(remap[int(i)] for i in m.groups())
        return f"Udr{a}_{b}"

    card = re.sub(r"Udr(\d+)_(\d+)", relabel, card)
    verify_cuts(card, order)
    card = re.sub(r"^#Vegas_calls .*", "#Vegas_calls "+grid, card, flags=re.M)
    extra = f"#Parallelization 0\n#Random {seed}\n"
    if scheme != "default" or ("#Kinematical_scheme" in card and order != exported):
        card = sampling_order(card, order, None if scheme in ("default", "photons") else exported[2:])
    return card.replace("#END",extra+"#END")


def report(folder, order, engine, seed, shared, source):
    log = folder / "prt_1"
    card = (folder / "session.dat").read_text()
    actual = "".join(re.search(r"#Subprocess 1 \( (.*?) \)",card)[1].replace("->",",").split(",")).replace(" ","")
    if actual != order:
        raise ValueError(f"Subprocess order changed: {actual} vs {order}")
    verify_cuts(card, actual)
    for key, expected in (("EE", 0.31333),("Me",0.0005)):
        if not math.isclose(float(re.search(r"\b"+key+r"\s*=\s*(\S+)",card)[1]),expected):
            raise ValueError("Wrong QED parameter "+key)
    rows = [line.split()[2:5] for line in log.read_text().splitlines() if line.strip().startswith("< >")]
    if len(rows) != 2:
        raise ValueError("Expected warmup and production VEGAS summaries in "+str(log))
    # CalcHEP runVegas.c stores sums over production iterations. Verify
    # against the printed summary before using the unrounded estimate.
    printed,percent,calls = map(float,rows[-1])
    raw = re.search(r"#Vegas_integral\s+(.+)",card)[1].split()
    variance,total,total_sq = map(float,raw[:3])
    iterations = int(raw[3])
    grid = re.search(r"#Vegas_calls\s+(.+)",card)[1]
    expected = [int(pair.split("x")[1]) for pair in grid.split()]
    production = log.read_text().split("#END")[-1]
    actual_iterations = [len(re.findall(r"^\s*\d+\s",stage,re.M)) for stage in production.split("< >")[:2]]
    if (iterations != expected[-1] or actual_iterations != expected or int(raw[5]) != calls
            or raw[6] != "1" or "Bad Precision" in production or "Negative points" in production):
        raise ValueError(f"Incomplete or invalid VEGAS run in {folder}: {actual_iterations} of {expected}")
    pb,error = total / iterations, math.sqrt(variance) / iterations
    if not (0 < pb < math.inf and 0 < error < math.inf and calls > 0):
        raise ValueError("Invalid VEGAS result")
    delta = 100*error/pb
    if not (math.isclose(printed,pb,rel_tol=5.1e-5) and math.isclose(percent,delta,rel_tol=5.1e-3)):
        raise ValueError("Printed and saved VEGAS results disagree")
    chi2 = ((total_sq - total*pb)*iterations/((iterations-1)*variance) if iterations>1 else None)
    return dict(pb=pb,error_pb=error,error_percent=delta,calls=int(calls),chi2_per_dof=chi2,
                warmup_calls=int(rows[0][2]),engine=engine,order=order,source=source,
                seed=seed,shared_seed=shared,log=str(log),grid=re.search(r"#Vegas_calls\s+(.+)",card)[1],
                parallelization=int(re.search(r"#Parallelization\s+(\d+)",card)[1]))


def run(args, engine):
    n, k = map(int, args.family.split("-"))
    source = "CalcHEP native QED" if engine == "native" else f"HEPCAT model {engine} via SPINAS and CalcHEP"
    key = f"{args.family}-{engine}"
    project = args.projects / f"{args.family}-{'4' if engine=='native' else engine}"
    out = args.output
    order = generated_order(project)
    if engine == "native":
        folder = out / args.family / "native"
        exe = folder / "results/n_calchep"
        if args.native_library:
            source += " (independently generated process library)"
        if args.reuse and exe.exists():
            order = native_order(exe)
        else:
            exe, order = native_build(args.calchep, folder, order, args.native_library)
    else:
        folder = out / key
        exe = folder / "results/n_calchep"
        if not (args.reuse and exe.exists()):
            subprocess.run(["cmake", "-S", project, "-B", folder, "-DCMAKE_BUILD_TYPE=Release"], check=True)
            subprocess.run(["cmake", "--build", folder, "--target", "n_calchep", "-j1"], check=True)
    grid = args.grid or {4:"20000x3 150000x4",5:"10000x5 50000x6",6:"20000x8 50000x6"}.get(n,"400x3 1000x4")
    seed = args.seed or hashlib.sha256(f"{args.family}-{args.tag}-{'' if args.shared_seed else engine}".encode()).hexdigest()[:12].upper()
    card = session(project, order, grid, seed, args.scheme)
    work = folder / "results" / args.tag
    (work / "aux").mkdir(parents=True)
    shutil.copy2(exe, work / "n_calchep")
    (work / "input.dat").write_text(card)
    (work / "aux/session.dat").write_text(card)
    subprocess.run([args.calchep / "bin/run_vegas"], cwd=work, check=True)
    result = report(work, order, engine, seed, args.shared_seed, source)
    result["log"] = str(Path(result["log"]).relative_to(out))
    if engine == "native" and args.native_library:
        result["library"] = os.path.relpath(args.native_library, out)
        with args.native_library.open("rb") as file:
            digest = hashlib.sha256()
            for chunk in iter(lambda: file.read(1024*1024), b""):
                digest.update(chunk)
        result["library_sha256"] = digest.hexdigest()
    print(key, json.dumps(result), flush=True)
    save_json(work / "result.json", result)
    collect(out)


def save_json(path, data):
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as tmp:
        json.dump(data, tmp, indent=2, sort_keys=True, allow_nan=False)
        tmp.write("\n")
    Path(tmp.name).replace(path)


def collect(out):
    """Audit completed runs and select the most recent per family and engine."""
    records = {}
    paths = list(out.glob("[4-9]-[1-4]-[45]/results/**/result.json"))
    paths += list(out.glob("[4-9]-[1-4]/native/**/result.json"))
    if not paths:
        raise FileNotFoundError(f"No completed CalcHEP runs in {out}")
    for path in sorted(paths,key=lambda p:p.stat().st_mtime_ns):
        meta = json.loads(path.read_text())
        folder = path.parent
        engine, order = meta["engine"], meta["order"]
        key = f"{len(order)}-{order.count('e')}-{engine}"
        record = report(folder, order, engine, meta["seed"], meta["shared_seed"], meta["source"])
        record["log"] = str((folder / "prt_1").relative_to(out))
        for field in ("library", "library_sha256"):
            if field in meta:
                record[field] = meta[field]
        records[key] = record
    save_json(out / "results.json", records)
    print("Verified",len(records),"CalcHEP results in",out,flush=True)


def shared_events(args):
    """Apply native CalcHEP to existing accepted points without a new integration."""
    events = args.shared_events
    momenta = events / "momenta.bin"
    n,k = args.family.split("-")
    if not momenta.is_file() or momenta.stat().st_size % (32*int(n)):
        raise ValueError("Missing or malformed momenta.bin")
    if (events / "ch.bin").exists():
        raise FileExistsError(events / "ch.bin")
    ch = args.calchep
    args.output.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=args.output) as tmp:
        tmp = Path(tmp)
        lib = args.native_library
        if lib is None:
            src = args.output / args.family / "native/results"
            if not (src / "sqme.c").is_file():
                raise FileNotFoundError("Generate a native process first or provide --native-library")
            files = sorted(s for s in src.glob("*.c") if s.name not in {"scale.c","observable.c","VandP.c"})
            lib = tmp / "matrix.so"
            flag = "-dynamiclib" if sys.platform == "darwin" else "-shared"
            subprocess.run(["cc","-fPIC",flag,"-O1","-I"+str(ch / "include"),*files,
                            ch / "lib/sqme_aux.so","-o",lib],check=True)
        exe = tmp / "shared_ch"
        subprocess.run(["c++","-O2","-std=c++17","-I"+str(ch / "include"),
                        Path(__file__).with_name("shared_ch.cpp"),"-ldl","-o",exe],check=True)
        rates = events / "ch.partial"
        subprocess.run([exe,n,k,momenta,rates,lib],check=True)
        if rates.stat().st_size * 4 * int(n) != momenta.stat().st_size:
            raise ValueError("Incomplete CalcHEP rates")
        rates.replace(events / "ch.bin")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collect", action="store_true", help="Recheck completed runs and rebuild results.json")
    parser.add_argument("--shared-events", type=Path, help="Write native ch.bin for this common event folder")
    parser.add_argument("family", nargs="?", choices=[f"{n}-{k}" for n in range(4,10) for k in range(1,n//2+1)])
    parser.add_argument("--calchep", type=Path, default=ROOT.parent / "CalcHEP/calchep_3.9.2")
    parser.add_argument("--projects", type=Path, default=MC / "projects")
    parser.add_argument("--output", type=Path, default=MC / "ch")
    parser.add_argument("--engine", choices=ENGINES, action="append")
    parser.add_argument("--native-library", type=Path, help="Use a prebuilt native CalcHEP process library")
    parser.add_argument("--reuse", action="store_true", help="Reuse previously built n_calchep binaries")
    parser.add_argument("--tag", default="integrated", help="Use a fresh name for each repetition")
    parser.add_argument("--grid", help="VEGAS warmup and measurement calls, e.g. '5000x5 20000x6'")
    parser.add_argument("--scheme", choices=["photons","exported","default"], default="photons",
                        help="Decay order, recast in each engine's final leg order")
    parser.add_argument("--seed", help="Explicit 12-digit hexadecimal RNG seed")
    parser.add_argument("--shared-seed", action="store_true", help="Pair runs using a common initial RNG stream")
    args = parser.parse_args()
    if args.seed and not re.fullmatch(r"[0-9a-fA-F]{12}",args.seed):
        parser.error("Invalid 12-digit hexadecimal seed")
    if args.seed and len(args.engine or ENGINES)>1 and not args.shared_seed:
        parser.error("For multiple engines an explicit seed requires --shared-seed")
    if args.grid and not re.fullmatch(r"[1-9]\d*x[1-9]\d* [1-9]\d*x[1-9]\d*",args.grid):
        parser.error("Invalid warmup and measurement grid")
    if not re.fullmatch(r"[A-Za-z0-9_-]+",args.tag):
        parser.error("Invalid tag")
    for field in ("calchep","projects","output","native_library"):
        if getattr(args,field):
            setattr(args,field,getattr(args,field).resolve())
    os.environ["CALCHEP"] = str(args.calchep)
    if args.collect:
        return collect(args.output)
    if not args.family:
        parser.error("Specify a QED family or --collect")
    if args.shared_events:
        return shared_events(args)
    for engine in args.engine or ENGINES:
        run(args, engine)


if __name__ == "__main__":
    main()
