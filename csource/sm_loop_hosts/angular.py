"""Deterministic integration of finite unpolarized two-body SPINAS weights.

The exported hc_event callback takes physical CM momenta (two beams first).
It includes the incident spin and color average, the outgoing symmetry
factor and any crossing. Only the two-body flux and phase space remain.
"""

import ctypes
import math


PB_PER_GEV2 = 389379338.0  # pb per GeV^(-2), as in the angular cross checks


def _finite(x):
    return type(x) in (float, int) and math.isfinite(x)


def validate(data, order=8, max_order=128, rtol=1.e-6, atol_pb=0.):
    """Check the physical export and refinement settings before building."""
    if (data.get('status') != 'available' or data.get('incoming_count') != 2
            or not isinstance(data.get('legs'), (tuple, list)) or len(data['legs']) != 4
            or data.get('pdf') is not False or data.get('widths') != 0
            or data.get('weight') not in ('loop squared', 'Born + 2 Re(Born* virtual)')
            or data.get('radiation') or data.get('inclusive_qcd')):
        raise ValueError('Angular quadrature requires a finite unpolarized 2 to 2 weight '
                         'at fixed energy, without PDFs, widths or additional radiation')
    if data.get('map_cut') or data.get('angular_map', 'linear') != 'linear':
        raise ValueError('Quadrature uses the physical cosine directly. Omit survey maps.')
    masses = data.get('masses')
    if (not isinstance(masses, (tuple, list)) or len(masses) != 4 or
            not all(_finite(x) and x >= 0 for x in masses)):
        raise ValueError('Expected four finite nonnegative masses in physical order')
    energy, cut = data.get('energy_GeV'), data.get('abs_cos_max')
    if (not _finite(energy) or energy <= max(sum(masses[:2]), sum(masses[2:]))
            or not 0 < (energy*energy)*(energy*energy) < math.inf):
        raise ValueError('Set the CM energy above both two-particle thresholds')
    if not _finite(cut) or not 0 < cut < 1:
        raise ValueError('Angular quadrature requires 0 < cut < 1')
    if type(order) != int or type(max_order) != int or order < 2 or max_order < 2*order:
        raise ValueError('Use integer quadrature orders with order >= 2 and max_order >= 2*order')
    if not (_finite(rtol) and 0 <= rtol < 1 and _finite(atol_pb) and atol_pb >= 0
            and (rtol or atol_pb)):
        raise ValueError('Use 0 <= rtol < 1 and atol_pb >= 0 with a positive tolerance')


def _legendre(order):
    """Yield the Gauss-Legendre abscissas and weights for [-1,1] in pairs."""
    for i in range(1, (order+1)//2+1):
        x = math.cos(math.pi*(i-.25)/(order+.5)) if 2*i <= order else 0.
        for _ in range(20):
            # Recurrence for P_(n-1), P_n, then one Newton step for P_n = 0.
            previous, p = 1., x
            for n in range(2, order+1):
                previous, p = p, ((2*n-1)*x*p-(n-1)*previous)/n
            sine2 = (1-x)*(1+x)
            derivative = order*(previous-x*p)/sine2
            change = p/derivative
            if abs(change) <= 2.e-16:
                break
            x -= change
        else:
            raise ArithmeticError('Gauss-Legendre root iteration did not converge')
        w = 2/(sine2*derivative**2)
        if x:
            yield -x, w
        yield x, w


def _momentum(energy, a, b):
    # sqrt(lambda(s,a^2,b^2)) / (2 sqrt(s)), factored at the two thresholds.
    return math.sqrt((energy-(a+b))*(energy+(a+b)) *
                     (energy-(a-b))*(energy+(a-b))) / (2*energy)


def integrate(provider, data, order=8, max_order=128, rtol=1.e-6, atol_pb=0.):
    """Refine the CM angular integral until the last two estimates agree.

    The change between orders is a convergence diagnostic, without a
    Monte Carlo interpretation or a rigorous error bound. A capped run
    retains its estimates even when the requested tolerance is missed.
    """
    validate(data, order, max_order, rtol, atol_pb)
    energy, cut = data['energy_GeV'], data['abs_cos_max']
    a, b, c, d = data['masses']
    pin = _momentum(energy, a, b)
    pout = _momentum(energy, c, d)
    if not (0 < pin < math.inf and 0 < pout < math.inf):
        raise ValueError('Unresolved CM momentum at this energy')
    factor = PB_PER_GEV2*(pout/pin)/(32*math.pi*energy**2)
    ea, eb = math.hypot(pin, a), math.hypot(pin, b)
    ec, ed = math.hypot(pout, c), math.hypot(pout, d)
    momenta = (ctypes.c_double*16)(ea, 0., 0., pin, eb, 0., 0., -pin,
                                   ec, 0., 0., 0., ed, 0., 0., 0.)
    event = ctypes.CDLL(str(provider)).hc_event
    event.argtypes = [ctypes.POINTER(ctypes.c_double)]
    event.restype = ctypes.c_double

    def weight(x):
        z = cut*x
        px, pz = pout*math.sqrt((1-z)*(1+z)), pout*z
        momenta[9], momenta[11] = px, pz
        momenta[13], momenta[15] = -px, -pz
        value = event(momenta)
        if not math.isfinite(value) or (value < 0 and data['weight'] == 'loop squared'):
            raise ValueError(f'Invalid event weight at cos(theta) = {z:.17g}')
        return value

    history = []
    calls = 0
    while True:
        # hc_event evaluates the unsplit signed weight at physical momenta.
        # The linear change to z = cut*x supplies the only cut Jacobian.
        terms = [w*weight(x) for x, w in _legendre(order)]
        value = factor*cut*math.fsum(terms)
        if not math.isfinite(value):
            raise ValueError('Nonfinite integrated cross section')
        calls += order
        difference = abs(value-history[-1]['value_pb']) if history else None
        # Two grids can both miss a narrow contribution. Require both to
        # see some support, even when an odd signed integrand cancels exactly.
        nonzero = sum(t != 0 for t in terms)
        history.append(dict(order=order, value_pb=value, difference_pb=difference,
                            nonzero_calls=nonzero))
        converged = (difference is not None and nonzero > 0 and history[-2]['nonzero_calls'] > 0
                     and difference <= max(atol_pb, rtol*abs(value)))
        if converged or order == max_order:
            return dict(value_pb=value, difference_pb=difference, order=order,
                        calls=calls, converged=converged, history=history,
                        rtol=rtol, atol_pb=atol_pb)
        order = min(2*order, max_order)
