"""Restore the massive internal-quark rational term in private MadLoop models.

The loop_qcd_qed_sm UFO includes R2_QQ_2 only for the two heavy slots.
When the u,d,c,s masses are enabled, the same QCD coupling must multiply
each of those masses on an exchanged quark. Copy the UFO's top rule and
verify the result against its bottom rule. This affects neither the gluon
two-point function nor a Yukawa coupling, field or mass counterterm.
"""
import re


def required(legs, order):
    # The two incident bosons exchange quarks on the open line. For
    # charged currents the mixing matrix is diagonal in this benchmark.
    # A colorless lepton pair producing q qbar by neutral exchange has
    # no internal quark propagator in the Born amplitude.
    return (order == 'QCD' and legs[2].lower() in ('u', 'd', 'c', 's')
            and all(b in ('A','Z','h','W+','W-','G') for b in legs[:2]))


def _block(text, name):
    matches = re.findall(r'(?ms)^'+name+r'\s*=.*?\)\s*(?=\n\s*\n|\Z)', text)
    if len(matches) != 1:
        raise ValueError('Unexpected UFO definition of '+name)
    return matches[0].rstrip()


def _coupling(couplings, q):
    src = _block(couplings, 'R2_QQt')
    if src.count('R2_QQt') != 2 or src.count('MT') != 1:
        raise ValueError('Unexpected heavy QCD rational coupling')
    return src.replace('R2_QQt', 'R2_QQ'+q).replace('MT', 'M'+q.upper())


def _vertex(vertices, q):
    src = _block(vertices, 'V_R2TT')
    replacements = {'V_R2TT': 'V_R2'+q.upper()*2, 'P.t': 'P.'+q,
                    'R2_QQt': 'R2_QQ'+q}
    if 'L.R2_QQ_2' not in src or 'C.R2_QQt' not in src:
        raise ValueError('Missing heavy QCD rational vertex')
    for key, value in replacements.items():
        src = src.replace(key, value)
    return src


def _check(couplings, vertices, flavors):
    for q in flavors:
        for text, name, expected in [
                (couplings, 'R2_QQ'+q, _coupling(couplings,q)),
                (vertices, 'V_R2'+q.upper()*2, _vertex(vertices,q))]:
            if _block(text,name).split() != expected.split():
                raise ValueError('Incomplete internal-quark rational term '+name)


def extend(root):
    """Apply once, before importing the freshly created private EWR2 UFO."""
    folder = root/'models/EWR2'
    c, v = folder/'CT_couplings.py', folder/'CT_vertices.py'
    if any(p.is_symlink() for p in (folder,c,v)) or any(folder.glob('*.pkl')):
        raise ValueError('Need an unused private EWR2 model')
    couplings, vertices = c.read_text(), v.read_text()
    _check(couplings, vertices, 'b')
    for q in 'udcs':
        old = _block(vertices, 'V_R2'+q.upper()*2)
        massive = _vertex(vertices, q)
        light = massive.replace(', L.R2_QQ_2', '').replace(',(0,1,0):C.R2_QQ'+q, '')
        if old.split() != light.split() or 'R2_QQ'+q in couplings:
            raise ValueError('Unexpected light-quark rational term '+q)
        couplings += '\n\n'+_coupling(couplings,q)+'\n'
        vertices = vertices.replace(old, massive)
    _check(couplings, vertices, 'udcsb')
    c.write_text(couplings)
    v.write_text(vertices)


def verify(work, folder, legs):
    """Check both the private UFO and the actual DP and QP virtual calls."""
    model = work/'MG/models/EWR2'
    _check((model/'CT_couplings.py').read_text(), (model/'CT_vertices.py').read_text(), 'udcsb')
    virt, = (folder/'SubProcesses').glob('P0_*/V0_*')
    if tuple(legs[:2]) == ('W+', 'W-'):
        # The W-pair exchange carries the isodoublet partner.
        expected = [dict(U='D', D='U', C='S', S='C')[legs[2].upper()]]
    else:
        expected = sorted(f.upper() for f in legs[2:])
    for prefix in ('', 'mp_'):
        src = ''.join(f.read_text() for f in virt.glob(prefix+'helas_calls_ampb_*.f'))
        flavors = sorted(re.findall(r'\bR2_QQ([UDCSBT])\b', src))
        if (flavors != expected or 'R2_QQ_1_0(' in src
                or src.count('R2_QQ_1_R2_QQ_2_0(') != len(expected)):
            raise ValueError('Incomplete internal-quark mass term in '+prefix+'helas_calls')
