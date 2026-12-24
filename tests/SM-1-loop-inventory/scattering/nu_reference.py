#!/usr/bin/env python3
"""Independent signed Feynman checks with incident charged leptons."""
import argparse
import csv
from itertools import product
from functools import lru_cache
from math import acosh, log, pi, sqrt
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'checks/exchange-pair-reference'))
import exchange as ex

def generate(folder, output):
    ww, direct = ex.ww, ex.direct
    rows, previous = [], {}
    worst = 0.
    for scale in (1,2):
        tensor, moments = ex.integrals(folder/"ew-weak-lower-reference.so",scale)
        points = []
        for f,n,(E,x) in product("eml",direct.neutrinos,direct.grid):
            event = ex.Scattering(f,n,E,x,scale)
            sbox = direct.boxes(tensor,f,n,E,x)
            tbox = None
            if ex.ch.partners[n]==f:
                tbox = ex.crossed_boxes(moments,event)
                np.testing.assert_allclose(tbox,ex.crossed_boxes(moments,event,True),
                                           atol=1.e-12,rtol=1.e-11)
            points.append((event,sbox,tbox))
        library = folder/"ew-ww-current-reference.so"
        tensor = ww.tensors(library)
        if scale!=1:
            lib=ex.ct.CDLL(str(library.resolve()))
            lib.start.argtypes=[ex.ct.c_double]
            lib.start.restype=ex.ct.c_int
            if lib.start(ww.z*scale*scale)!=113:
                raise ArithmeticError("Expected binary128 COLLIER")
        current=lru_cache(None)(direct.current)
        for r,sbox,tbox in points:
            f,n,E,x=r.beam,r.field,r.energy,r.cosine
            incoming=current(tensor,f,0,E,x,scale,inverse=True)
            outgoing=current(tensor,n,1,E,x,scale,inverse=True)
            B,V=direct.feynman_sum(incoming,outgoing,sbox,E,scale,inverse=True)
            if tbox is not None:
                Bt,Vt=ex.charged_exchange(tensor,r,tbox)
                B,V=B-Bt,V-Vt
            uv,finite,ir=V
            norm=np.linalg.norm(B)
            if not norm or not np.isfinite([B,uv,finite,ir]).all():
                raise ValueError("Invalid amplitude")
            y=E*E/(2*r.mass**2)-1
            soft=2*ww.C*ww.e**2*((acosh(y)-1j*pi)/sqrt(1-1/y**2)-1)
            off=np.ones(B.shape,bool)
            off[:,:,0,1]=False
            key=(f,n,E)
            delta=0. if scale==1 else abs(finite-previous[key]-log(4)*ir).max()
            previous[key]=finite
            error=max(abs(B.imag).max(),abs(uv).max(),abs(ir-soft*B).max(),delta,
                      max(abs(a[off]).max() for a in (B,uv,finite,ir)))/norm
            print(f,n,E,scale,error,flush=True)
            worst=max(worst,error)
            for a,b in product((0,1),repeat=2):
                j=(a,b,0,1)
                rows.append([f,n,E,x,scale*sqrt(ww.z),2*a-1,2*b-1,-1,1,
                             B[j].real,ir[j].real,ir[j].imag,finite[j].real,finite[j].imag])
    if worst>1.e-10 or len(rows)!=144:
        raise ValueError('Incomplete grid or failed signed controls')
    with output.open('w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('beam field energy cosine mu h1 h2 h3 h4 born ir_re ir_im re im'.split())
        writer.writerows(rows)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    generate(args.folder,args.output)
