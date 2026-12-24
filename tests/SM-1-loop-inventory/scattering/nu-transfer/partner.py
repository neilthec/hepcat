"""Independent W exchange with oriented momenta for either neutrino charge."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

folder=Path(__file__).resolve().parents[1]/'quark-transfer'
sys.path.insert(0,str(folder))
spec=spec_from_file_location('partner_reference',folder/'reference.py')
transfer=module_from_spec(spec)
spec.loader.exec_module(transfer)


def charged_boxes(tensor,r,reverse):
    """Determine timelike or spacelike exchange from the directed lines."""
    w=transfer.charged(r)
    return transfer.cr.boxes(tensor,w,w.t<0,True,reverse)


def charged_amplitude(tensor,r,scale,box,rotate):
    """Retain the weak singlet sector before the elastic row exchange."""
    w=transfer.charged(r)
    B,V=transfer.cr.w_exchange(tensor,w,w.t<0,box,scale,rotate,transfer.frame)
    return B[0,0],V[0,0]
