#!/usr/bin/env python3
"""Project the absorptive part of each MadLoop weak box interference."""
import csv
from pathlib import Path
import shlex
import subprocess
import sys

sys.dont_write_bytecode = True
import boxes


def link_projection(name, folder):
    # MadLoop weights the loop integrand with the conjugate Born
    # amplitude before reduction. The ordinary interface takes the real
    # part after reduction. Change that one projection in a second object.
    source = (folder/'CT_interface.f').read_text()
    project = 'NORMALIZATION*2.0D0*DBLE(RES(1))'
    if source.count(project) != 1:
        raise ValueError('Unexpected MadLoop finite projection')
    imag = source.replace(project, project.replace('DBLE', 'DIMAG'))
    (folder/'CT_imag.f').write_text(imag)
    links = Path(name+'.build').read_text().splitlines()
    command, = [shlex.split(x) for x in links if '-o check check_sa.o ' in x]
    subprocess.run([command[0], '-fPIC', '-ffixed-line-length-132',
                    '-c', 'CT_imag.f', '-o', 'CT_imag.o'], cwd=folder, check=True)
    command[command.index('check')] = 'check_imag'
    command[command.index('CT_interface.o')] = 'CT_imag.o'
    subprocess.run(command, cwd=folder, check=True)


def project_sector(field, sector):
    name = sector+field
    folder = boxes.compile_probe(name, sector, field)
    link_projection(name, folder)
    params = boxes.physical.inputs()
    worst = 0.
    for point in [(500., .3), (750., .79)]:
        direct, spins = boxes.scan(folder, params, 4, sample=point)
        rows, hel = boxes.scan(folder, params, 4, 'check_imag', point)
        _, rev = boxes.scan(folder, params, 5, 'check_imag', point)
        if any(a[:-1] != b[:-1] for a, b in zip(direct, rows)):
            raise ValueError('The projection changed the tree or poles')
        born, = [row[3] for row in rows if tuple(row[:2]) == point]
        for h, parts in sorted(hel.items()):
            if parts[:-1] != spins[h][:-1]:
                raise ValueError('Fixed-spin tree or pole changed')
            worst = max(worst, max(abs(x-y)/born for x, y in zip(parts, rev[h])))
            yield [sector, 'e'+field, *point, params['MU_R'], *h, parts[0], parts[-1]]
    print(name, 'imaginary reversal / Born', worst, flush=True)
    if worst > 1.e-11:
        raise ValueError('Unstable absorptive term')


if __name__ == '__main__':
    with Path('imaginary.csv').open('w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('sector channel energy costheta mu h1 h2 h3 h4 born imaginary'.split())
        for sector in boxes.SECTORS:
            for field in ('b', 'm'):
                writer.writerows(project_sector(field, sector))
