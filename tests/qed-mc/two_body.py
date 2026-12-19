"""Cut-aware deterministic two-body integral to audit the VEGAS error scale."""
from array import array
from math import tanh, pi, fsum, sqrt, isclose
import subprocess
import tempfile

from shared import ROOT, W, M, Y, PT, PZ, BEAMS, PB


def integrate(path, pairs, count):
    # Both final particles have energy W/2. At equal masses their rapidities
    # are opposite. The azimuth integrates out and Delta R is at least pi.
    energy=W/2
    p=sqrt(energy**2 - (M if pairs==2 else 0.)**2)
    beta=p/energy
    limit=min(tanh(Y)/beta, sqrt(1-(PT/p)**2))
    sample=path/"point.bin"
    weights=[]
    with sample.open("wb") as f:
        for i in range(count+1):
            c=limit*(2*i/count-1)
            x,z=p*sqrt(1-c*c),p*c
            event=BEAMS+[(energy,x,0,z),(energy,-x,0,-z)]
            array("d",(v for q in event for v in q)).tofile(f)
            weights.append(1 if i in (0,count) else 4 if i%2 else 2)
    tag=f"4-{pairs}"
    results={}
    for engine,cmd,suffix in [
        ("ch",path/"ch",[ROOT.parent/"ch/lib"/(tag+".dylib")]),
        ("mg",ROOT/"mg/shared_mg",[]),
        *[(m,ROOT/"shared_model",[ROOT/"programs"/(tag+"-"+m+".dylib")]) for m in ("4","5")]]:
        out=path/(engine+".bin")
        subprocess.run([cmd,"4",str(pairs),sample,out,*suffix],check=True)
        rates=array("d",out.read_bytes())
        assert len(rates)==count+1 and all(0<x<float("inf") for x in rates)
        integral=fsum(w*r for w,r in zip(weights,rates))*(2*limit/count)/3
        results[engine]=integral*PB*(p/PZ)/(32*pi*W**2)
    return results


if __name__=="__main__":
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        from pathlib import Path
        path=Path(temp)
        subprocess.run(["c++","-O2","-std=c++17","-I../CalcHEP/calchep_3.9.2/include",
                        Path(__file__).with_name("shared_ch.cpp"),"-ldl","-o",path/"ch"],check=True)
        for pairs in (1,2):
            prev=integrate(path,pairs,4096)
            result=integrate(path,pairs,8192)
            print(f"4-{pairs}",result,flush=True)
            for key in result:
                assert isclose(result[key],prev[key],rel_tol=1.e-6)
                assert isclose(result[key],result["mg"],rel_tol=1.e-9)
