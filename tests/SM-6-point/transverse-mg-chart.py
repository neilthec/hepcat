"""Replay the generated MadGraph matrix at conserved binary128 massive kinematics."""
import ctypes
from decimal import Decimal, localcontext
import fcntl
import json
from pathlib import Path
import re
import subprocess


def prepare(cache, parameters):
    """Compile an alternate input bridge; reuse the precision matrix, HELAS and MODEL object files."""
    generated = cache/'generated'
    original = json.loads((generated/'precision-result.json').read_text())
    if original.get('Status') != 'READY' or original.get('MantissaBits') != 113:
        raise ValueError('independent MadGraph binary128 build missing')
    outputs = cache/'conserved-input'
    outputs.mkdir(exist_ok=True)
    with (outputs/'build.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        precision = generated/'precision'
        loaded = dict(l.split() for l in parameters.read_text().splitlines())
        # The generated couplings use this literal for Pi. Use its exact value
        # when mapping the specified HEPCAT e, G_F, M_Z to MadGraph's input scheme.
        match = re.search(r'(?i)parameter\s*\(\s*pi\s*=\s*([0-9.]+)[dD]0\)',
                          (generated/'process/Source/MODEL/couplings.f').read_text())
        if not match:
            raise ValueError('unrecognized MadGraph convention for its Pi constant')
        with localcontext() as context:
            context.prec = 53
            inverse_alpha = Decimal(4)*Decimal(match.group(1))/Decimal(loaded['EE'])**2
        # The standard LHA reader uses twenty-character fields. Give its
        # original card to setpara, then set the four independent inputs at
        # the requested precision and recalculate with the unmodified COUP.
        independent = {'AEWM1': str(inverse_alpha), 'MDL_GF': loaded['GF'],
                       'MDL_MZ': loaded['MZ'], 'MDL_MH': loaded['Mh']}
        checked = {'MDL_MW': loaded['MW'], 'MDL_SW': loaded['SW'], 'MDL_EE': loaded['EE']}
        setter = ["      integer function hepcat_wide_inputs()", "      implicit none",
                  "      include 'coupl.inc'", "      include 'input.inc'"]
        for key, value in independent.items():
            setter.append(f"      {key}={value}_16")
        setter.extend(["      call coup()", "      hepcat_wide_inputs=0"])
        for key, value in checked.items():
            setter.append(f"      if(abs({key}-{value}_16).gt.1e-26_16) hepcat_wide_inputs=2")
        setter.append('      end')
        param_source = outputs / 'matched-input.f'
        content = '\n'.join(setter)+'\n'
        if param_source.exists() and param_source.read_text() != content:
            raise ValueError('different electroweak input for the same reference cache')
        param_source.write_text(content)
        library = outputs / 'matched-matrix.so'
        if not library.is_file():
            source = (precision/'bridge.f90').read_text()
            source = source.replace('  call setParamLog(.false.)',
                                    '  integer, external :: hepcat_wide_inputs\n  call setParamLog(.false.)')
            source = source.replace('merge(0,1,digits(1.0_16)==113)',
                                    'merge(hepcat_wide_inputs(),1,digits(1.0_16)==113)')
            # Each frozen momentum component arrives as two binary64 numbers. Their
            # sum is formed in binary128 before calling the unchanged independent MATRIX.
            source = source.replace('_evaluate(p, helicities, answer)', '_evaluate(p, tail, helicities, answer)')
            source = source.replace('_sum(p, answer)', '_sum(p, tail, answer)')
            source, n = re.subn(r'real\(c_double\), intent\(in\) :: p\(4,(\d+)\)',
                                r'real(c_double), intent(in) :: p(4,\1), tail(4,\1)', source)
            if n != 2 or source.count('real(p,kind=16),') != 2:
                raise ValueError('unexpected independent helicity bridge')
            source = source.replace('real(p,kind=16),', 'real(p,kind=16)+real(tail,kind=16),')
            bridge = outputs/'bridge.f90'
            bridge.write_text(source)
            temp = outputs/'matrix.tmp'
            with (outputs/'build.log').open('w') as log:
                setter_obj = outputs / 'matched-input.o'
                model = generated / 'process/Source/MODEL'
                subprocess.run([original['FortranCompiler'], *original['FortranFlags'], '-I' + str(model),
                                '-c', str(param_source), '-o', str(setter_obj)], check=True, stdout=log, stderr=subprocess.STDOUT)
                subprocess.run([original['FortranCompiler'], '-fPIC', '-shared', '-o', str(temp), str(bridge),
                                str(setter_obj), str(precision/'matrix.o'), str(precision/'libmodel.a'), str(precision/'libdhelas.a')],
                               cwd=outputs, check=True, stdout=log, stderr=subprocess.STDOUT)
            temp.replace(library)
        lib=ctypes.CDLL(str(library))
    if lib.hepcat_mg_initialize() != 0:
        raise RuntimeError('high-precision electroweak model did not initialize')
    doublep=ctypes.POINTER(ctypes.c_double)
    lib.hepcat_mg_evaluate.argtypes=[doublep,doublep,ctypes.POINTER(ctypes.c_int),doublep]
    lib.hepcat_mg_evaluate_sum.argtypes=[doublep,doublep,doublep]
    return lib


def matrix(library, components, state):
    with localcontext() as context:
        context.prec = 58
        exact = [Decimal(v) for v in components]
        coarse = [float(x) for x in exact]
        tail = [float(x-Decimal.from_float(y)) for x,y in zip(exact,coarse)]
    if len(coarse)!=24:
        raise ValueError('expected six physical momentum vectors')
    vectors=(ctypes.c_double*24)
    result=ctypes.c_double()
    if state is None:
        library.hepcat_mg_evaluate_sum(vectors(*coarse),vectors(*tail),ctypes.byref(result))
    else:
        library.hepcat_mg_evaluate(vectors(*coarse),vectors(*tail),state,ctypes.byref(result))
    return result.value
