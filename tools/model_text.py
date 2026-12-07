"""Convert existing HEPCAT model rows to editable spinor-bracket expressions.

Run with an ampsN.mdl file (and its sibling prtclsN.mdl) and an output path.
Existing arithmetic and external-particle order are retained. The HEPCAT
readers infer spin versus helicity for ordinary endpoints from particle masses.
"""
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
import re

_ENDPOINT = r'Spinor\["(?:Spin|Helicity|Polarization)","(?:Angle|Square)",[0-9]+\]'
_MOMENTUM = r'Mom\[(?:[0-9]+|Multiparticle\[[0-9,]+\])\]'
_INSERTED_SUM = r'\(Mom\[[0-9]+\](?:\+Mom\[[0-9]+\])+\)'
_CHAIN = re.compile(r'SpinorChain\[(' + _ENDPOINT + r')((?:,(?:' + _MOMENTUM
                    + '|' + _INSERTED_SUM + r'))*),(' + _ENDPOINT + r')\]')
_END_PARTS = re.compile(r'Spinor\["(\w+)","(\w+)",([0-9]+)\]')
_INSERTION = re.compile(r'Mom\[(?:([0-9]+)|Multiparticle\[([0-9,]+)\])\]')
_PROPAGATOR = re.compile(r'PropDen\[Mom\[Multiparticle\[([1-9](?:,[1-9])+)\]\],([A-Za-z]\w*|0)\]')
_ADD, _MULTIPLY, _RECIPROCAL, _POWER, _ATOM = range(5)


def _brackets(match, massive):
    def endpoint(text):
        kind, chirality, label = _END_PARTS.fullmatch(text).groups()
        if int(label) < 1 or (massive is not None and int(label) > len(massive)):
            raise ValueError('spinor leg outside the model row: ' + label)
        if kind == 'Polarization':
            return chirality, 'p' + label
        if massive is None:
            return chirality, ('s' if kind == 'Spin' else 'h') + label
        expected = 'Spin' if massive[int(label) - 1] else 'Helicity'
        return chirality, ('' if kind == expected else ('s' if kind == 'Spin' else 'h')) + label

    left, first = endpoint(match[1])
    right, last = endpoint(match[3])
    labels = [first]
    for insertion in re.finditer(_INSERTED_SUM + '|' + _MOMENTUM, match[2]):
        word = insertion[0]
        if word.startswith('('):
            labels.append('(' + '+'.join('p' + leg for leg in re.findall(r'[0-9]+', word)) + ')')
        else:
            number, group = _INSERTION.fullmatch(word).groups()
            labels.append(number or '(' + group.replace(',', '+') + ')')
    labels.append(last)
    delimiter = '' if all(len(i) == 1 and i.isdigit() for i in labels) else ','
    return ('<' if left == 'Angle' else '[') + delimiter.join(labels) + ('>' if right == 'Angle' else ']')


def _literal(text, massive):
    if 'SpinorChain[' in text:
        text = _CHAIN.sub(lambda m: _brackets(m, massive), text)
        if 'SpinorChain[' in text:
            raise ValueError('unsupported spinor chain: ' + text[:160])
    if 'PropDen[' in text:
        def propagator(m):
            s = 's' + m[1].replace(',', '')
            return s if m[2] == '0' else '(' + s + '-' + m[2] + '^2)'
        text = _PROPAGATOR.sub(propagator, text)
    return text


def _group(term, minimum):
    string, order = term
    return string if order >= minimum else '(' + string + ')'


def _expression_record(operation, args):
    if operation == '+':
        parts = [args[0][0]]
        for term, _ in args[1:]:
            parts.extend((' - ', term[1:]) if term.startswith('-') else (' + ', term))
        return ''.join(parts), _ADD
    if operation == '*':
        pieces = [_group(args[0], _MULTIPLY)]
        for item in args[1:]:
            word = _group(item, _MULTIPLY)
            pieces.append(word[1:] if item[1] == _RECIPROCAL else '*' + word)
        return ''.join(pieces), _MULTIPLY
    if operation == '^' and len(args) == 2:
        base, exponent = args
        b = _group(base, _ATOM)
        if exponent[0] == '-1':
            return '1/' + b, _RECIPROCAL
        e = _group(exponent, _ATOM)
        return b + '^' + e, _POWER
    raise ValueError('unsupported arithmetic record ' + operation)


def _shared(text, massive):
    if not text.endswith(']'):
        raise ValueError('unterminated Shared expression')
    records = text[7:-1].split(';')
    # Free a rendered subexpression once all its uses have been printed.
    # This bounds temporary storage without introducing names in the .mdl file.
    nodes, uses = [], []
    for record in records:
        if len(record) > 1 and record[1] == ':':
            if not re.fullmatch(r'[+*^]:[0-9]+(?:,[0-9]+)+', record):
                raise ValueError('invalid Shared operation: ' + record)
            if record[0] == '^' and record.count(',') != 1:
                raise ValueError('a power needs two operands')
            refs = tuple(int(s) - 1 for s in record[2:].split(','))
            if any(i < 0 or i >= len(nodes) for i in refs):
                raise ValueError('invalid Shared reference')
            for i in refs:
                uses[i] += 1
            nodes.append((record[0], refs))
        else:
            if not record:
                raise ValueError('empty Shared leaf')
            nodes.append(record)
        uses.append(0)
    values = []
    for node in nodes:
        if isinstance(node, str):
            s = _literal(node, massive)
            # Shared leaves in older tables are elementary operands or parenthesized
            # expressions. A signed number needs grouping as the base of a power.
            if re.fullmatch(r'-[0-9]+', s):
                term = (s, _MULTIPLY)
            elif (re.fullmatch(r'\w+|\(-?\d+/\d+\)', s)
                  or _CHAIN.fullmatch(node) or _PROPAGATOR.fullmatch(node)
                  or re.fullmatch(r'[<\[]\d+[>\]]', s)):
                term = (s, _ATOM)
            else:
                # The legacy reader permits arbitrary expressions as leaves.
                # In particular, (a+b)*(c+d) cannot be treated as one atom.
                term = ('(' + s + ')', _ATOM)
        else:
            op, refs = node
            term = _expression_record(op, [values[i] for i in refs])
            for i in refs:
                uses[i] -= 1
                if uses[i] == 0:
                    values[i] = None
        values.append(term)
    return values[-1][0]


def readable_expression(text, particles=None, masses=None):
    """Return a stored model expression in ordinary arithmetic and spinor notation.

    Supply particles and a name-to-mass dictionary to use e.g. <13> for
    inferred spinors. Without this information, endpoint kinds are explicit.
    """
    massive = None if particles is None or masses is None else [
        str(masses[p]) != '0' for p in particles]
    if text.startswith('LegOrbit['):
        if not text.endswith(']'):
            raise ValueError('unterminated LegOrbit expression')
        groups, replacements, common, summand = text[9:-1].split(';', 3)
        return ('LegOrbit[' + groups + ';' + replacements + ';'
                + _literal(common, massive) + ';'
                + (_shared(summand, massive) if summand.startswith('Shared[')
                   else _literal(summand, massive)) + ']')
    return _shared(text, massive) if text.startswith('Shared[') else _literal(text, massive)


def convert_model(source, target):
    particle_table = source.with_name(source.name.replace('amps', 'prtcls', 1))
    masses = {}
    for row in particle_table.read_text().splitlines():
        cols = [s.strip() for s in row.split('|')]
        if len(cols) >= 7 and cols[4].lstrip('-').isdigit():
            masses[cols[1]] = masses[cols[2]] = cols[5]
    # Parse the complete table before replacing the requested output.
    with TemporaryDirectory(dir=target.parent) as directory:
        staged = Path(directory) / target.name
        with source.open() as src, staged.open('w') as out:
            for row in src:
                if not any(k in row for k in ('Shared[', 'SpinorChain[', 'PropDen[')):
                    out.write(row)
                    continue
                cols = row.rstrip('\n').split('|')
                particles = [p.strip() for p in cols[:-2] if p.strip()]
                formula = cols[-1]
                cols[-1] = (formula[:len(formula) - len(formula.lstrip())]
                            + readable_expression(formula.strip(), particles, masses)
                            + formula[len(formula.rstrip()):])
                out.write('|'.join(cols) + ('\n' if row.endswith('\n') else ''))
        if target.exists():
            staged.chmod(target.stat().st_mode & 0o777)
        staged.replace(target)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.source.resolve() == args.output.resolve():
        parser.error('use a separate output file')
    convert_model(args.source, args.output)
