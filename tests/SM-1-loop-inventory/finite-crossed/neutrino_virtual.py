"""Independent MadLoop Z-neutrino elastic and Higgs transition probes."""
import argparse
import csv
from itertools import product
from math import fsum, isfinite
from pathlib import Path
import sys

from inverse import ROOT, ENERGY, angles, weight
from neutrino import cases


def generate(args, grid):
    sys.path.insert(0,str(ROOT/"tests/checks/neutrino-boson-madloop"))
    import neutrinos as n
    from pair_terms import external_data, varied_inputs, Z, H, mp
    v=n.virtual
    source,legs=list(cases())[args.index]
    if weight(source)=="loop squared":
        raise ValueError("Use the loop-induced event export instead")
    field=source[2]
    neutrino="ve~" if legs[1]!=field else "ve"
    hel=1 if neutrino.endswith("~") else -1
    first,last=legs[0].lower()+" "+neutrino,legs[2].lower()+" "+neutrino
    key=legs[0]+"nu"+legs[2]+"nu"
    v.decays.prepare(args.madgraph.resolve(),args.ufo.resolve())
    v.physical.pair.generate(key,["import model FullDecays-full",
        f"generate {first} > {last} QED=2 QCD=0 [virt=QED]"])
    active=len(v.SPINS[legs[0]])
    combos=list(product(v.SPINS[legs[0]],(-1,1),v.SPINS[legs[2]],(-1,1)))
    ordered="".join(source[:2])
    folder=v.compile_orders(key,n.TREES[ordered+"nu"],first,last,2*active,len(combos))
    cfg=v.matching_card("nu",field)
    mi,mf=[cfg["MZ" if x=="Z" else "MH"] for x in (legs[0],legs[2])]
    expected=[mi,0.,mf,0.,cfg["MZ"],cfg["MW"],cfg["MH"],cfg["MU_R"]]
    raw=v.read_orders(key,folder,Path(key+".raw"),cfg,grid,expected,set(combos),1)
    # Only the active chiral neutrino state couples. For two Z ends
    # both orderings have the same relative shift. For Zh the internal
    # mass variation is evaluated at the spacelike momentum transfer.
    external=external_data(field,"ew","physical")[3][0]
    dz,_,_,dv,_,base,_,wave_h,_=varied_inputs("ew")
    for coord, rows in raw.items():
        e,z=map(mp.mpf,coord)
        if ordered=="ZZ":
            shift=external+2*base
        else:
            transfer=-(e*e-Z)*(e*e-H)*(1-z)/(2*e*e)
            shift=external+base+wave_h+dz/Z-dv+dz/(transfer-Z)
        born,finite,poles=[],[],[]
        for (_,i,_,j),(b,value,pole,double) in rows.items():
            if i!=hel or j!=hel:
                if abs(b)+abs(value)+abs(pole)>1.e-20:
                    raise ValueError("Sterile neutrino coupling in reference")
                continue
            born.append(b)
            finite.append(value.real)
            poles.append(pole.real)
        B=fsum(born)
        if B<=0 or abs(fsum(poles)+2*B*complex(shift.uv+shift.ir).real)>1.e-8*B:
            raise ValueError(f"Invalid Born or uncancelled pole at {coord}")
        yield coord,(B+fsum(finite)+2*B*complex(shift.finite).real)/active


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--index",type=int,choices=[i for i,(s,t) in enumerate(cases())
                                              if weight(s)!="loop squared"],required=True)
    p.add_argument("--madgraph",type=Path,required=True)
    p.add_argument("--ufo",type=Path,required=True)
    args=p.parse_args()
    if any(Path.cwd().iterdir()):
        p.error("Run from an empty directory")
    grid=[(ENERGY,z) for _,z,_ in angles()]
    data=dict(generate(args,grid))
    if set(data)!=set(grid) or not all(map(isfinite,data.values())):
        raise ValueError("Missing point or invalid reference")
    with open("direct.tsv","w") as out:
        writer=csv.writer(out,delimiter="\t",lineterminator="\n")
        writer.writerow(("order","cosine","weight","square"))
        for n,z,w in angles():
            writer.writerow((n,z,w,data[ENERGY,z]))
