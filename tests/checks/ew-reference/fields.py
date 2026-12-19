"""Independent conversion of six residue conventions, at the MadLoop inputs."""
import csv
import sys

from unitary import Bosons, Unitary, mp


def rows():
    for mh in (125, 140):
        params = dict(mw='80.419', mh=mh)
        f, u = (cls(**params).counterterms() for cls in (Bosons, Unitary))
        for label in ('HH','WW','ZZ','AA','AZ','ZA'):
            key = 'dZ_' + label
            diff = f[key] - u[key]
            yield [mh,label,*[mp.nstr(mp.chop(x),20)
                              for x in (diff.uv, diff.ir, diff.finite)]]


if __name__ == '__main__':
    mp.mp.dps = 55
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['mh','field','uv','ir','finite'])
    writer.writerows(rows())
