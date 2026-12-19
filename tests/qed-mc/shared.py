#!/usr/bin/env python3
"""Matched, importance-sampled QED integrals, separate from either event generator."""
import argparse
from array import array
import csv
from itertools import combinations
import math
from pathlib import Path
import random
import subprocess

ROOT = Path(__file__).resolve().parents[1]/"results/qed-mc/shared"
W, M, PT, Y, DR = 1000., .0005, 10., 2.5, .4
PB = 389379660.
PZ = math.sqrt((W/2-M)*(W/2+M))
BEAMS = [(W/2,0.,0.,PZ), (W/2,0.,0.,-PZ)]
FAMILIES = [f"{n}-{k}" for n in range(4,10) for k in range(1,1+n//2)]


def event(n, k, rng):
    # Sample N-1 transverse vectors up to a common scale, plus their rapidities.
    # The remaining particle balances three-momentum. The root fixes total energy.
    N = n-2
    order = list(range(N))
    rng.shuffle(order)
    b = order.pop()
    masses = [M]*(2*k-2)+[0.]*(n-2*k)
    lo = math.log(W/(2*PT))
    rays = []
    for j,i in enumerate(order):
        r = math.exp(-lo*rng.random()) if j else 1.
        y = rng.uniform(-Y,Y)
        phi = rng.uniform(-math.pi,math.pi)
        rays.append((i,r,phi,math.cosh(y),math.sinh(y)))
    bx = -sum(r*math.cos(phi) for _,r,phi,_,_ in rays)
    by = -sum(r*math.sin(phi) for _,r,phi,_,_ in rays)
    br = math.hypot(bx,by)
    t = W / (sum(r*cy for _,r,_,cy,_ in rays) +
             math.hypot(br,sum(r*sy for _,r,_,_,sy in rays)))
    if min([t*br]+[t*r for _,r,_,_,_ in rays]) < PT:
        return None
    p = [None]*N
    for _ in range(5):
        deriv, zprime, z = 0.,0.,0.
        for i,r,phi,cy,sy in rays:
            pt = t*r
            mt = math.hypot(masses[i],pt)
            p[i] = (mt*cy,pt*math.cos(phi),pt*math.sin(phi),mt*sy)
            z -= mt*sy
            deriv += pt*pt*cy/mt
            zprime -= pt*pt*sy/mt
        e = math.hypot(masses[b],br*t,z)
        p[b] = (e,t*bx,t*by,z)
        excess = sum(v[0] for v in p)-W
        if abs(excess) < 1.e-10:
            break
        t *= 1-excess/(deriv+((br*t)**2+z*zprime)/e)
    else:
        raise ArithmeticError("phase-space root failed")
    pt2, ys, phis = [], [], []
    for e,x,y,z in p:
        pt2.append(x*x+y*y)
        ys.append(math.atanh(z/e))
        phis.append(math.atan2(y,x))
        if abs(ys[-1])>Y or pt2[-1]<PT**2:
            return None
    for i,j in combinations(range(N),2):
        if math.hypot(ys[i]-ys[j],math.remainder(phis[i]-phis[j],math.tau)) < DR:
            return None
    # Integrate the transverse delta function first. For spectator i, the
    # remaining Jacobian in d(log t) is E_i d(sum E)/d(log t) = D_i.
    # Average the N proposal densities before inverting (balance heuristic).
    den = 0.
    for i in range(N):
        d = pt2[i] + sum(pt2[j]*math.cosh(ys[i]-ys[j])*
                         math.sqrt((pt2[i]+masses[i]**2)/(pt2[j]+masses[j]**2))
                         for j in range(N) if i!=j)
        den += pt2[i]*d
    phi = ((math.tau**(4-3*N)/2**N) * (math.tau*2*Y)**(N-1) *
           lo**(N-2)*(N-1)*N * math.prod(pt2)/den)
    return BEAMS+p, phi*PB/(4*W*PZ)


def sample(path,n,k,trials,seed):
    rng = random.Random(seed)
    weights = array("d")
    with (path/"momenta.bin").open("wb") as f:
        for _ in range(trials):
            point = event(n,k,rng)
            if point:
                momenta, weight = point
                weights.append(weight)
                array("d",(x for q in momenta for x in q)).tofile(f)
    if not weights:
        raise ValueError("No events pass the cuts")
    with (path/"weights.bin").open("wb") as f:
        weights.tofile(f)
    print(path.name,len(weights),"/",trials,"accepted",flush=True)


def stats(xs, trials):
    # The other proposals carry zero weight and are included in the divisor.
    mean = math.fsum(xs)/trials
    variance = math.fsum((x-mean)**2 for x in xs)+(trials-len(xs))*mean**2
    return mean,math.sqrt(variance/(trials*(trials-1)))


def calculate(root,tag,trials,seed,engines):
    n,k = map(int,tag.split("-"))
    path = root / f"{tag}-{trials}-{seed}"
    if not path.exists():
        path.mkdir()
        sample(path,n,k,trials,seed)
    weights = array("d",(path/"weights.bin").read_bytes())
    if (not 0 < len(weights) <= trials or not all(0<w<math.inf for w in weights)
            or (path/"momenta.bin").stat().st_size != 4*n*len(weights)*weights.itemsize):
        raise ValueError(f"Bad or incomplete phase-space sample {path}")
    values = {}
    for model in ("4","5","mg","ch"):
        result = path/(model+".bin")
        if model in engines and not result.exists():
            command = [root/("mg/shared_mg" if model=="mg" else "shared_model"),
                       str(n),str(k),path/"momenta.bin",result.with_suffix(".tmp")]
            if model!="mg":
                command.append(root/"programs"/f"{tag}-{model}.dylib")
            subprocess.run(command,check=True)
            result.with_suffix(".tmp").replace(result)
        if result.exists():
            rates = array("d",result.read_bytes())
            if len(rates)!=len(weights) or not all(0<x<math.inf for x in rates):
                raise ValueError(f"Bad amplitudes {result}")
            xs = [w*x for w,x in zip(weights,rates)]
            values[model] = xs
            print(tag,model,*stats(xs,trials),flush=True)
    if not {"4","5","mg"}.issubset(values):
        return
    ref = values["mg"]
    mu,err = stats(ref,trials)
    row = dict(legs=n,pairs=k,photons=n-2*k,trials=trials,accepted=len(weights),seed=seed,
               mg_pb=mu,mg_error_pb=err,eff_events=math.fsum(ref)**2/math.fsum(x*x for x in ref))
    for model in ("4","5","ch"):
        if model not in values:
            continue
        xs = values[model]
        diff = [x-y for x,y in zip(xs,ref)]
        change,uncertainty = stats(diff,trials)
        prefix = "ch" if model=="ch" else "model"+model
        row[prefix+"_pb"],row[prefix+"_error_pb"] = stats(xs,trials)
        row[prefix+"_relative_difference"] = change/mu
        row[prefix+"_paired_error_pb"] = uncertainty
        row[prefix+"_max_point_difference"] = max(abs(x-y)/max(x,y) for x,y in zip(xs,ref))
    with (path/"summary.csv").open("w") as f:
        writer = csv.DictWriter(f,row,lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tags",nargs="*",default=FAMILIES)
    p.add_argument("--seed",type=int,default=20261218)
    p.add_argument("--trials",type=int)
    p.add_argument("--engines",nargs="+",choices=["4","5","mg"],default=["4","5","mg"])
    p.add_argument("--root",type=Path,default=ROOT)
    args = p.parse_args()
    for tag in args.tags:
        if tag not in FAMILIES or (args.trials is not None and args.trials<2):
            p.error("Invalid family or sample count")
        n,k = map(int,tag.split("-"))
        trials = args.trials or {4:20000,5:10000,6:4000,7:1500,8:600,9:160}[n]
        calculate(args.root,tag,trials,args.seed+100*n+k,args.engines)
