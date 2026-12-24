"""Physical fermion beams in an electroweak boson-pair SPINAS project."""
from finite_order import CONJUGATE, STATES

BOSONS = {"A", "h", "Z", "W+", "W-"}
QUARKS = set("udcsbt")
FERMIONS = QUARKS | {"e", "m", "l", "ne", "nm", "nl"}


def conjugate(field):
    if field.lower() in QUARKS:
        return field.swapcase()
    return CONJUGATE[field]


def states(field):
    return 6 if field.lower() in QUARKS else STATES[field]


def reorder(data, requested):
    """Apply CPT to the two-body coefficients only. Real radiation is sewn anew."""
    source = data["legs"]
    target = list(requested)
    gluons=data["provider"]=="gluon_quark"
    if (data["provider"] not in ("boson_pair","gluon_quark") or data.get("status")!="available"
            or data.get("incoming_count")!=2 or data.get("radiation")!="massive subtraction"
            or "boson_inverse" in data or len(target)!=4 or len(source)!=4
            or (gluons and ("G" not in source[:2] or "_" in data["channel"]))
            or any(x not in BOSONS and not (gluons and x=="G") for x in source[:2])
            or any(x.lower() not in FERMIONS for x in source[2:])):
        raise ValueError("Expected an original model-1 boson-pair export")
    for a,b in ((0,0),(1,0),(0,1),(1,1)):
        indices = [2+a,3-a,b,1-b]
        if [conjugate(source[i]) for i in indices]!=target:
            continue
        # Simultaneous charge conjugation and crossing leaves the
        # all-outgoing charges invariant. Their order does change.
        mapping = dict(source=source,indices=indices,method="CPT",virtual_cosine_sign=(-1)**(a+b),
                       source_states=states(source[0])*states(source[1]),
                       beam_states=states(target[0])*states(target[1]))
        return dict(data,legs=target,masses=[data["masses"][i] for i in indices],
                    outgoing_charge_thirds=[data["outgoing_charge_thirds"][i] for i in indices],
                    boson_inverse=mapping)
    raise ValueError("Expected a conjugated pair of fermion beams and the corresponding bosons")


def check_photon_cut(data, roots, fraction):
    # The two hard targets must be distinguishable from a vetoed photon.
    # The minimum hard photon energy occurs at maximal recoil, opposite
    # to the pair boost: (s (1-x) - m_other^2) / (2 sqrt(s)).
    for i in (2,3):
        if data["legs"][i]=="A" and 2*fraction >= 1-(data["masses"][5-i]/roots)**2:
            raise ValueError("Lower --radiation-fraction to separate hard and vetoed photons")
