#!/usr/bin/env python3
"""Recompute the Born-normalized residuals for completed physical W grids."""
import argparse
import csv
from pathlib import Path

from compare import ALL, LIMIT, channels, elastic, normdiff, process


def parse(path):
    table={}
    for row in path.read_text().splitlines()[1:]:
        e,z,*cols=row.split()
        point=(float(e),float(z))
        spin=tuple(map(int,cols[:4]))
        cells=table.setdefault(point,{})
        if spin in cells or len(cols)!=9:
            raise ValueError('Bad helicity or repeated point in '+str(path))
        cells[spin]=tuple(map(float,cols[4:]))
    return table


def validate(root,index,legs):
    actual=parse(root/'spinas.txt')
    control=parse(root/'reference.tsv')
    fields=process(legs)[0]
    expected={tuple(2*i for i in spin) for spin in elastic.spins(fields)}
    expected.add(ALL)
    label=' '.join(legs[:2])+' -> '+' '.join(legs[2:])
    with (root/'points.tsv').open() as stream:
        rows=list(csv.DictReader(stream,delimiter='\t'))
    if len(rows)!=16 or len(control)!=16 or actual.keys()!=control.keys():
        raise ValueError('Missing point grid for '+label)
    worst=0.
    checked=set()
    for row in rows:
        point=(float(row['energy']),float(row['cosine']))
        if (point in checked or point[0]!=500 or not abs(point[1])<.8 or
                row['process']!=label or int(row['index'])!=index or
                int(row['projections'])!=len(expected)-1 or
                actual[point].keys()!=expected or control[point].keys()!=expected):
            raise ValueError('Inconsistent point or spin set for '+label)
        checked.add(point)
        values=control[point]
        residuals=[normdiff(actual[point][h],values[h],values[ALL][0]) for h in expected]
        err=tuple(map(max,zip(*residuals)))
        if tuple(float(row[k]) for k in ('max_born','max_pole','max_finite'))!=err:
            raise ValueError('Mismatched grid summary for '+label)
        worst=max(worst,*err)
    if not worst<LIMIT:
        raise ValueError('Failed virtual interference comparison for '+label)
    return index,label,'compared',16*(len(expected)-1),16,worst,root.parent.name


def reports(root):
    for index,legs in enumerate(channels()):
        files=sorted(root.glob('point-*/'+str(index)+'/points.tsv'))
        valid=[f.parent for f in files if (f.parent/'complete').is_file()]
        if len(valid)>1:
            raise ValueError('Repeated successful W comparison at index '+str(index))
        if valid:
            yield validate(valid[0],index,legs)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--require-complete',action='store_true')
    args=p.parse_args()
    rows=list(reports(args.root))
    with args.output.open('w') as stream:
        writer=csv.writer(stream,delimiter='\t',lineterminator='\n')
        writer.writerow('index process status fixed_spin_count average_count max_scaled_error job'.split())
        writer.writerows(rows)
    print(len(rows),'of 26 W crossings with direct MadLoop comparisons')
    if args.require_complete and len(rows)!=26:
        raise ValueError('Incomplete W virtual comparison')


if __name__=='__main__':
    main()
