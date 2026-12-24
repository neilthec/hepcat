"""Spin-level checks shared by both direct Compton MadLoop references."""
import csv
import math
from pathlib import Path


def project(tables,grid,legs,colors,initial,allowed,variations):
    """Check the fixed Born term and charged cusps before averaging each order."""
    for point in grid:
        cols={}
        norm=math.fsum(x[0] for x in tables[point].values())/initial
        for spin,record in tables[point].items():
            B=record[0]
            if spin not in allowed:
                if max(map(abs,record))>1.e-25*norm:
                    raise ValueError('Nonzero sterile spin '+str((legs,point,spin)))
                continue
            b,local,expected=variations(*point,spin)
            if abs(B-b)>1.e-10*norm:
                raise ValueError('Born mismatch '+str((legs,point,spin,B,b,norm)))
            row=[B]
            for i,(pole,finite) in enumerate(local):
                if not i or colors==3:
                    F,P=record[1+i*3:3+i*3]
                    # The captured complex phase precedes the color average.
                    P=complex(P.real,P.imag/colors)+pole
                    F=complex(F.real,F.imag/colors)+finite
                    if abs(P-expected[i])>1.e-9*norm:
                        raise ValueError('Pole mismatch '+str((legs,point,spin,i,P,expected[i],norm)))
                    row.extend([P.real,P.imag,F.real,F.imag])
                else:
                    row.extend([0.]*4)
            a,b,c,d=spin
            cols[2*a,b,2*c,d]=row
        if not (len(cols)==len(allowed) and norm>0):
            raise ValueError('Missing physical spin or nonpositive spin sum')
        cols[()]=[math.fsum(x)/initial for x in zip(*cols.values())]
        yield point,cols


def write(index,fields,combine,mz):
    name='compton'+str(index)
    with Path(name+'.csv').open('w') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow('process field energy cosine mu h1 h2 h3 h4 born ew_ir_re ew_ir_im ew_re ew_im qcd_ir_re qcd_ir_im qcd_re qcd_im'.split())
        for process,field in fields:
            base={}
            worst=0.
            for scale in (1,2):
                mu=mz*scale
                for point,rows in combine(field,scale):
                    norm=rows[()][0]
                    for h,row in rows.items():
                        if not all(map(math.isfinite,row)):
                            raise ValueError('Nonfinite result')
                        if scale==1:
                            base[point,h]=row
                        else:
                            b=base[point,h]
                            err=max(abs(x-b[k]-(math.log(4)*b[k-2] if k in (3,4,7,8) else 0))
                                    for k,x in enumerate(row))
                            worst=max(worst,err/norm)
                        w.writerow([process,field,*point,mu,*(h or ('',)*4),*row])
            print(index,process,field,'scale residual',worst,flush=True)
            if worst>1.e-9:
                raise ValueError('Failed scale check')
