#!/usr/bin/env python3
"""Shared MadLoop driver for loop-induced 2 to 2 scattering."""
import argparse
import csv
from itertools import product
from math import fsum, isfinite
from pathlib import Path
import re
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'neutral-decay-zero-madloop'))
from zeros import inputs, physical


def setup():
    model = Path('MG/models/loop_qcd_qed_sm')
    card = (model/'restrict_with_b_mass_no_widths.dat').read_text()
    values = dict(inputs(), epsUV=1.12, epsIR=1.13)
    (model/'restrict_ggleptons.dat').write_text(physical.set_card(card,values))


def export(name, process, incoming='g g', order='QCD'):
    script = ['set automatic_html_opening False', 'set auto_update 0',
              'set nb_core 1', 'set output_dependencies external',
              'set ninja None', 'set collier None', 'set gauge Feynman',
              'import model loop_qcd_qed_sm-ggleptons',
              f'generate {incoming} > {process} [noborn={order}]',
              f'output madevent {name} -f', 'quit', '']
    Path(name+'.mg5').write_text('\n'.join(script))
    with Path(name+'.log').open('w') as log:
        subprocess.run(['MG/bin/mg5_aMC', name+'.mg5'], stdout=log,
                       stderr=subprocess.STDOUT, check=True)
    print('Generated',name,flush=True)


def compile_probe(name, final, counts, driver, symmetry=1, flows=1, *,
                  incoming='g g', order='QCD', initial_count=256, required_masses=None):
    process = incoming+' > '+final
    loops,rational,poles = (*counts,0) if len(counts)==2 else counts
    if f"0 Born, {loops} loops, {rational} R2, {poles} UV" not in Path(name+".log").read_text():
        raise ValueError("Unexpected loop classes in "+name)
    root = Path(name)
    folder, = (root/"SubProcesses").glob("PV*")
    source = (folder/"loop_matrix.f").read_text()
    ident = initial_count*symmetry
    flow = (folder/"compute_color_flows.f").read_text()
    if (not re.search(r"Process: "+re.escape(process)+r" (?:WEIGHTED<=\d+ )?\[ noborn = "+order+r" \]", source)
            or not re.search(r"DATA IDEN/\s*"+str(ident)+"/", source)
            or not all(x in flow for x in (f"NLOOPFLOWS={flows})", "NLOOPAMPSO=1)",
                                            "COMMON/ML5_0_0_1_JAMPL/JAMPL"))):
        raise ValueError("Unexpected process, symmetry or color normalization")
    keys = "MU MD MS MC MB MT".split() if required_masses is None else required_masses
    vertices = "".join(f.read_text() for f in folder.glob("coef_construction_*.f"))
    if not all(re.search(r"\bMDL_"+key+r"\b", vertices) for key in keys):
        raise ValueError("Missing physical species in "+name)
    config, = (folder/"MadLoop5_resources").glob("*HelConfigs.dat")
    shutil.copyfile(config, name+".spins")
    model = root/"Source"
    card = root/"Cards/param_card.dat"
    values = inputs()
    text = re.sub(r"(# aS) \(Note: .*$", r"\1", card.read_text(), flags=re.M)
    text = physical.set_card(text, {k: x for k, x in values.items() if k != "MU_R"})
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
        (folder/"check_sa.o").unlink(missing_ok=True)
        (folder/"check_sa.f").write_text(driver)
        make(model, "libmodel", "libdhelas")
        make(folder, "check")
    return folder


def scan(name, folder, scale, energy, angle, mode, expected, shell=False, typed=False):
    spins = [tuple(map(int, s.split())) for s in Path(name+".spins").read_text().splitlines()]
    if sorted(spins) != expected:
        raise ValueError("Unrecognized spins in "+name)
    if typed and not shell:
        raise ValueError("The typed probe also restores the external shells")
    path = Path(("typed-" if typed else "shell-" if shell else "")+f"{name}-{scale}-{energy}-{angle}-{mode}.raw")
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
            probe = "./check_typed" if typed else "./check_shell" if shell else "./check"
            subprocess.run([probe], cwd=folder, input=f"{len(spins)} {energy} {angle} {scale}\n",
                           text=True, stdout=log, stderr=subprocess.STDOUT, check=True)
    return path, spins


def event(name, folder, scale, energy, angle, mode, raw_csv,
          configurations, masses, symmetry=1, daughter_spin_unit=1, shell=False):
    path, spins = scan(name, folder, scale, energy, angle, mode, configurations, shell)
    text = path.read_text()
    for key, expected in [("MLReductionLib", 1), ("CTModeRun", mode), ("UseLoopFilter", "F"),
                          ("UseQPIntegrandForCutTools", "T"), ("HelicityFilterLevel", 0)]:
        if not re.search(r"(?m)^ +> "+key+r"\s*=\s*"+str(expected)+r"\s*$", text):
            raise ValueError("Unexpected "+key+" in "+str(path))
    p = inputs()
    mu = p["MZ"]*scale
    expected = [*masses, p["MZ"], p["MW"], p["MH"], p["MT"], mu, p["aEWM1"], p["aS"]]
    settings, = [line for line in text.splitlines() if line.startswith("INPUT")]
    if list(map(float, settings.split()[1:])) != expected:
        raise ValueError("Wrong inputs in "+str(path))
    answers = [s.split()[1:] for s in text.splitlines() if s.startswith("ANSWER")]
    if [int(s[0]) for s in answers] != [-1, *range(1, len(spins)+1)]:
        raise ValueError("Incomplete helicity scan in "+str(path))
    total, fixed = None, {}
    rows = []
    for index, *values, status in answers:
        if int(status) != 120 or not all(map(isfinite, map(float, values))):
            raise ValueError("Failed reduction in "+str(path))
        born, sq, sp, dp, *amps = map(float, values)
        if born or sq < 0:
            raise ValueError("Unexpected squared amplitude in "+str(path))
        if index == "-1":
            total = (sq,sp,dp)
            continue
        i,j,h,k = spins[int(index)-1]
        finite,single,double = (complex(*amps[i:i+2]) for i in (0,2,4))
        # Tr(T^a T^b) = delta_ab/2. The fixed-spin MadLoop call
        # retains its initial color average and any final symmetry factor.
        calc = (abs(finite)**2, 2*(finite.conjugate()*single).real,
                abs(single)**2+2*(finite.conjugate()*double).real)
        row = sq,sp,dp
        bound = max(abs(sq),abs(sp),abs(dp),*map(abs,calc))
        if max(abs(x/(32*symmetry)-y) for x,y in zip(calc,row))>1.e-12*bound:
            raise ValueError("Color normalization failed in "+str(path))
        key = (2*i,2*j,daughter_spin_unit*h,daughter_spin_unit*k)
        fixed[key] = row
        raw_csv.writerow([name,energy,angle,mu,mode,*key,*amps,*row])
        if max(abs(single),abs(double))>1.e-15:
            raise ValueError("Pole in "+str(path))
        rows.append((name,energy,angle,mu,*key,64*symmetry*sq))
    for entries,native in zip(zip(*fixed.values()),total):
        if abs(fsum(entries)/4-native)>1.e-11*max(map(abs,entries)):
            raise ValueError("Incorrect MadLoop spin sum in "+str(path))
    return rows,(name,energy,angle,mu,symmetry*total[0])


def run(args, slots, points, label, build, check, is_zero, prefix=""):
    if not (args.reuse or args.replay):
        physical.pair.four.prepare(args.mg.resolve(),args.ufo.resolve())
        setup()
        for name in slots:
            export(name,slots[name])
    with (open(prefix+'averaged.csv','w') as avg,open(prefix+'helicity.csv','w') as spins,
          open(prefix+'coefficients.csv','w') as coeff):
        a,h,c = (csv.writer(f,lineterminator='\n') for f in (avg,spins,coeff))
        key = label+' energy cosine mu '
        a.writerow((key+'square').split())
        h.writerow((key+'h1 h2 h3 h4 square').split())
        c.writerow((key+'mode h1 h2 h3 h4 re im single_re single_im double_re '
                        'double_im square single_square double_square').split())
        for name in slots:
            folder = None if args.replay else build(name)
            for energy,angle in points:
                for scale,mode in product((1,2),(4,5)):
                    rows = check(name,folder,scale,energy,angle,mode,c)
                    if scale==1 and mode==4:
                        reference = rows
                        h.writerows(rows[:-1])
                        a.writerow(rows[-1])
                    delta = max(abs(row[-1]-ref[-1]) for row,ref in zip(rows,reference))
                    bound = 1.e-28 if is_zero(name) else 1.e-10*reference[-1][-1]
                    if delta>bound:
                        raise ValueError('Scale or reduction mode mismatch '+str((name,energy,delta,bound)))
                print(name,energy,reference[-1][-1],flush=True)


def arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('mg',type=Path)
    parser.add_argument('ufo',type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--reuse',action='store_true',help='rebuild existing exports')
    group.add_argument('--replay',action='store_true',help='read saved logs and spins')
    return parser.parse_args()
