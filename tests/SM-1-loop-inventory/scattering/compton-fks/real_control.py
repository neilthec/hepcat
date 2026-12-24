"""Matched checks of the real matrix element away from its limiting point."""
import csv
import math
from pathlib import Path
import statistics


def record(folder):
    """Log the first (least singular) real trial on each native trajectory."""
    source = folder/'SubProcesses/test_soft_col_limits.f'
    if source.is_symlink() or not source.resolve().is_relative_to(folder.resolve()):
        raise ValueError('Need a private diagnostic driver')
    text = source.read_text()
    key = '            limit(1)=fx*wgt\n            wlimit(1)=wgt\n'
    first,second,last = text.split(key)
    def marker(kind):
        return key+f"""            write(*,'(A,2I7,24ES26.16E3)') 'HC_REAL {kind} ',
     $          j_fks,j,limit(1),wlimit(1),xi_i_fks_ev,y_ij_fks_ev,
     $          ((p(l,k),l=0,3),k=1,nexternal)
"""
    if 'do j=1,nsofttests' not in first or 'do j=1,ncolltests' not in second:
        raise ValueError('Unexpected native limit test')
    source.write_text(first+marker('Soft')+second+marker('Collinear')+last)


def read(path):
    rows = {}
    for line in Path(path).read_text().splitlines():
        if not line.startswith('HC_REAL '):
            continue
        _,kind,sister,trial,*fields = line.split()
        key = (kind,int(sister),int(trial))
        values = tuple(map(float,fields))
        if (kind not in ('Soft','Collinear') or key in rows or len(values)!=24
                or not all(map(math.isfinite,values)) or values[1]<=0):
            raise ValueError('Invalid real trajectory')
        rows[key]=values
    return rows


def compare(output,labels):
    """Retain each observed difference. Require exactly the same physical draws."""
    before,after = [read(output/name) for name in ('baseline.log','stable.log')]
    sectors = {(kind,j) for kind,j,_ in before}
    complete = {(kind,j,i) for kind,j in sectors for i in range(1,101)}
    if (before.keys()!=after.keys() or set(before)!=complete or not sectors
            or any(sum(k==kind for k,_ in labels)!=sum(k==kind for k,_ in sectors)
                   for kind in ('Soft','Collinear'))):
        raise ValueError('Missing real trajectories')
    rows = []
    for key,(x,*phase) in before.items():
        y,*second = after[key]
        if phase!=second:
            raise ValueError('Changed momenta, FKS variables or Jacobian')
        norm = max(abs(x),abs(y))
        error = abs(x-y)/norm if norm else 0.
        rows.append((*key,*phase[:3],x,y,error))
    with (output/'real-control.tsv').open('w') as fp:
        table = csv.writer(fp,delimiter='\t',lineterminator='\n')
        table.writerow(('kind','sister','trial','jacobian','xi','y','original','stable','relative'))
        table.writerows(rows)
    errors = [row[-1] for row in rows]
    norm = math.fsum(abs(row[-3]) for row in rows)
    if not norm:
        raise ValueError('All sampled real weights vanish')
    return dict(trials=len(rows),maximum=max(errors),median=statistics.median(errors),
                weighted=math.fsum(abs(row[-3]-row[-2]) for row in rows)/norm)
