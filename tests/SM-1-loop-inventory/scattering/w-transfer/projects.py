#!/usr/bin/env python3
"""Check the strict symbolic, SPINAS and host order for every crossed W channel."""
import argparse
import csv
import importlib.util
import itertools
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from compare import HERE, ROOT, channels, incoming

spec=importlib.util.spec_from_file_location('w_reference',HERE/'virtual.py')
reference=importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)


def inventory():
    fields=('A','W+','W-','Z','h')
    pairs=list(itertools.combinations_with_replacement(fields,2))
    target=set()
    for beams,daughters in itertools.product(pairs,repeat=2):
        states=incoming((*beams,*daughters))
        if ('W+' in states and states.count('W+')==states.count('W-') and
                daughters!=('W+','W-')):
            target.add((*beams,*daughters))
    if len(target)!=26 or target!=set(channels()):
        raise ValueError('Incomplete physical W scattering coverage')


def projects(build):
    cli=build.resolve(strict=True)/'hepcat-loop'
    with TemporaryDirectory() as tmp:
        for index,legs in enumerate(channels()):
            project=Path(tmp)/str(index)
            command=[cli,ROOT/'models',*incoming(legs),'--require-crossing']
            subprocess.run([*command,'--spinas',project],check=True)
            with (project/'process.tsv').open() as stream:
                row,=csv.DictReader(stream,delimiter='\t')
            data=json.loads((project/'integration.json').read_text())
            expected='chargedboson.'+''.join(legs)+'.'
            if (reference.validate(data)!=legs or not row['selector'].startswith(expected)
                    or row['canonical_all_incoming'].split()!=list(incoming(legs))):
                raise ValueError('Wrong physical channel for '+str(legs))
            charge={'W+':3,'W-':-3}
            if data['outgoing_charge_thirds']!=[-charge.get(x,0) for x in incoming(legs)]:
                raise ValueError('Wrong charge for '+str(legs))
            if index in (0,10,19,24):
                for fmt in ('mathematica','latex'):
                    result=subprocess.run([*command,'--format',fmt,'--spinas',project/fmt],
                                          stdout=subprocess.PIPE,
                                          text=True,check=True)
                    if len(result.stdout)<100:
                        raise ValueError('Empty '+fmt+' result')
            print(index,*legs,flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build',type=Path)
    args=parser.parse_args()
    inventory()
    if args.build:
        projects(args.build)
