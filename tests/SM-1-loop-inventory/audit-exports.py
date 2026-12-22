#!/usr/bin/env python3
"""Exercise the symbolic selectors in the model 1 inventory, one at a time.

From the HEPCAT root run
  python3 tests/SM-1-loop-inventory/audit-exports.py BUILD/hepcat-loop-formulas

Optionally supply --wolfram-kernel /path/to/WolframKernel and/or
--pdflatex /path/to/pdflatex to parse held formulas and typeset math rows.
This checks the public export interface. It cannot certify physics agreement.
"""
import argparse
import csv
from functools import lru_cache
from itertools import islice
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MASS = re.compile(rb'ConstructiveDiagrams`Mass\[(\d+)\] -> '
                  rb'(?:([0])|ConstructiveDiagrams`ModelParameter\["(\w+)"|'
                  rb'HEPCATNative`Symbols`(\w+))')


def masses():
    result = {}
    with (ROOT / 'models/prtcls1.mdl').open() as source:
        for line in islice(source, 3, None):
            row = [x.strip() for x in line.split('|')]
            if len(row) >= 6:
                for particle in row[1:3]:
                    result[particle.split('.')[0]] = row[5]
    return result


def samples(legs, sector):
    for n, name in enumerate(('two', 'three', 'four'), start=2):
        if n not in legs:
            continue
        with (HERE / (name + '-point.tsv')).open() as source:
            for row in csv.DictReader(source, delimiter='\t'):
                if sector and row.get('sector') != sector:
                    continue
                if row['sample_selector'] == '-' and row['role'] == 'one-adjoint':
                    continue
                for selector in row['sample_selector'].split():
                    yield row['family'], selector


@lru_cache(None)
def four_point_orders(driver, family):
    """Use the same selector and momentum slots as the public constructor."""
    labels = family.split()
    if len(labels) != 4:
        raise ValueError('Four particles required for an angular audit')
    output = subprocess.run([driver.with_name('hepcat-loop'), 'models', *labels, '--list'],
                            cwd=ROOT, capture_output=True, text=True, timeout=360, check=True)
    orders = {}
    for line in output.stdout.splitlines():
        key, fields, *_ = line.split('\t')
        order = fields.split()
        if not key or key in orders or sorted(order) != sorted(labels):
            raise ValueError(f'Invalid constructor order for {family} in {line}')
        orders[key] = ' '.join(order)
    return orders


def check_rules(file, expected, ordered=False):
    with file.open('rb') as stream:
        header = stream.read(2048).split(b'},', 1)[0]
        stream.seek(max(0, file.stat().st_size - 64))
        if not header.startswith(b'{{') or not stream.read().rstrip().endswith(b'}'):
            raise ValueError(f'Malformed HEPCAT expression for {file.stem}')
    rules = MASS.findall(header)
    labels = [int(label) for label, *_ in rules]
    actual = [(zero or parameter or symbol).decode() for _, zero, parameter, symbol in rules]
    match = actual == expected if ordered else sorted(actual) == sorted(expected)
    if labels != list(range(1, len(expected) + 1)) or not match:
        raise ValueError(f'Check {file.stem} mass rules {labels}, {actual}, expected {expected}')


def write_math(folder, batch, engine):
    # The compact printer separates definitions by LaTeX line breaks.
    # Ordinary line wrapping inside a sum or fraction is not a break.
    with (folder / 'check.tex').open('w') as tex:
        print(r'\documentclass{article}\usepackage{amsmath,amssymb}\begin{document}', file=tex)
        for _, selector in batch:
            print(r'\typeout{Checking ' + selector + '}', file=tex)
            with (folder / (selector + '.tex')).open() as source:
                opened = False
                for line in source:
                    part = line.strip()
                    if not part:
                        continue
                    if not opened:
                        print(r'\setbox0=\hbox{$\scriptscriptstyle', file=tex)
                    print(part.removesuffix(r'\\').replace(' &= ', ' = ', 1), file=tex)
                    opened = not part.endswith(r'\\')
                    if not opened:
                        print('$}', file=tex)
                if opened:
                    print('$}', file=tex)
        print(r'\end{document}', file=tex)
    run_check([engine, '-halt-on-error', '-interaction=nonstopmode',
               '-no-shell-escape', '-draftmode', 'check.tex'], folder)


def run_check(command, directory, env=None):
    result = subprocess.run(command, cwd=directory, env=env, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=300)
    if result.returncode:
        raise ValueError(f"{command[0]} failed\n{result.stdout[-2000:]}")
    return result.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('driver', type=Path)
    subset = parser.add_mutually_exclusive_group()
    subset.add_argument('--legs', nargs='+', type=int, choices=[2, 3, 4], default=[2, 3, 4])
    subset.add_argument('--sector', choices=['bosons', 'one-pair', 'two-pairs'],
                        help='Select one four-point sector')
    parser.add_argument('--wolfram-kernel')
    parser.add_argument('--pdflatex')
    args = parser.parse_args()
    driver = args.driver.resolve()
    for tool in (args.wolfram_kernel, args.pdflatex):
        if tool and not shutil.which(tool):
            parser.error(f'Cannot find {tool}')
    fields = masses()
    remaining = samples(args.legs, args.sector)
    scratch = ROOT / 'tests/results'
    scratch.mkdir(exist_ok=True)
    seen = set()
    families = set()
    while batch := list(islice(remaining, 12)):
        with TemporaryDirectory(dir=scratch, prefix='sm-formulas-') as tmp:
            folder = Path(tmp)
            for family, selector in batch:
                if not re.fullmatch(r'[A-Za-z0-9+_.-]+', selector) or selector in seen:
                    raise ValueError(f'Invalid or repeated selector {selector}')
                seen.add(selector)
                families.add(family)
                formats = [('mathematica', '.wl')]
                if args.pdflatex:
                    formats.append(('latex', '.tex'))
                for fmt, suffix in formats:
                    out = folder / (selector + suffix)
                    with out.open('wb') as stream:
                        subprocess.run([driver, 'models', 'sm', selector, fmt],
                                       stdout=stream, cwd=ROOT, check=True, timeout=240)
                    if not out.stat().st_size:
                        raise ValueError(f'Empty {fmt} for {selector}')
                four = len(family.split()) == 4
                order = four_point_orders(driver, family)[selector] if four else family
                check_rules(folder / (selector + '.wl'), [fields[p] for p in order.split()], ordered=four)
            if args.wolfram_kernel:
                message = run_check([shutil.which(args.wolfram_kernel), '-script',
                                     HERE / 'check-exports.wl'], ROOT,
                                    dict(os.environ, HEPCAT_FORMULAS=tmp))
                if f'Parsed {len(batch)} formulas.' not in message:
                    raise ValueError(message[-1500:])
            if args.pdflatex:
                write_math(folder, batch, Path(shutil.which(args.pdflatex)).absolute())
            print(f'Checked {len(seen)} selectors through {batch[-1][1]}', flush=True)
    if not seen:
        raise ValueError('No selectors to test')
    print(f'{len(seen)} symbolic exports from {len(families)} rows including color controls.')
    if args.wolfram_kernel:
        print('Parsed each expression in a Wolfram kernel under HoldComplete.')
    if args.pdflatex:
        print('Typeset each LaTeX expression by math row.')


if __name__ == '__main__':
    main()
