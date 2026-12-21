#!/usr/bin/env python3
"""Transfer the external top residue convention with no fitted phase."""
import argparse
import csv
from functools import lru_cache
from itertools import permutations
from pathlib import Path
import sys
sys.dont_write_bytecode = True
import numpy as np
import massive as m


def top_residues():
    mass,Q,t = m.ch.species["t"]
    m.ew.fermions["t"] = (mass,m.ch.species["b"][0],Q,t)
    delta = [m.weak.as_array(F-U)[1].imag for F,U in
             zip(m.ew.external("t","F"),m.ew.external("t","U"))]
    if abs(delta[0])+abs(delta[2])>1.e-13 or not abs(delta[1])>1.e-6:
        raise ArithmeticError(("Unexpected residue difference",delta))
    return delta[1]


@lru_cache(None)
def tree(name,E,x,dL,circular):
    event = m.Event(name,E,x,"t")
    B = m.empty(*event.shape)
    for i,j in permutations(range(2)):
        first,last = event.legs[i],event.legs[j]
        A = m.vertex(first.field,"t",first.pol)
        C = m.vertex(last.field,"t",last.pol)
        K = m.inverse(event.r+first.p,event.m)
        value = m.pair_legs(C,m.compose(K,A))
        B -= value.swapaxes(-5,-6) if i else value
    a,b = event.legs
    if name=="Zh":
        P = np.array([1/m.z,*([1/(E**2-m.z)]*3)])
        source = 2*m.z/m.v*a.pol*m.b.metric*P
        B += np.einsum("ai,ijkmn->ajkmn",source,m.vertex("Z","t",np.eye(4)))[:,None]
    if name in ("hh","ZZ"):
        source = np.array([[-3*m.h/m.v]]) if name=="hh" else 2*m.z/m.v*m.b.dot(a.pol,b.pol)
        B += np.einsum("ab,jkmn->abjkmn",source,m.vertex("h","t",np.eye(4)[:1])[0])/(E**2-m.h)
    # Imaginary change of the two real on-shell residues. Each left endpoint
    # contributes half a field shift. No change of the projected top mass.
    left = np.array([[1.,.5],[.5,0.]])[:,:,None,None]
    T = event.contract(B)
    D = event.contract(B*left*(1j*dL))
    if circular:
        return (*m.circular(event,T),m.circular(event,D)[1])
    return event.labels,T,D


def generate(folder,output):
    dL = top_residues()
    print("Im(dL_F-dL_U)",dL)
    for source,target,axes in (("reference","physical-top","p1 p2"),("circular","physical-top-circular","h1 h2")):
        rows = []
        a,b = axes.split()
        with (folder/(source+".csv")).open() as stream:
            for r in csv.DictReader(stream):
                if r["sector"]!="ew" or r["field"]!="t":
                    continue
                E,x = float(r["energy"]),float(r["cosine"])
                labels,T,D = tree(r["process"],E,x,dL,source=="circular")
                idx = [list(map(str,axis)).index(r[k]) for axis,k in zip(labels,(a,b))]
                spins = [int(r[k]) for k in ("h3","h4")]
                idx += [(i+1)//2 for i in spins]
                i = tuple(idx)
                B = complex(float(r["born_re"]),float(r["born_im"]))
                V = complex(float(r["re"]),float(r["im"]))+D[i]
                if abs(B-T[i])>1.e-13 or (source=="circular" and abs((B.conjugate()*D[i]).real)>1.e-13):
                    raise ArithmeticError((r,T[i],D[i]))
                rows.append([*list(r.values())[:-2],V.real,V.imag])
        if len(rows)!=300:
            raise ArithmeticError("Missing top probes")
        m.save(rows,output/(target+".csv"),axes)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    generate(args.folder,args.output)
