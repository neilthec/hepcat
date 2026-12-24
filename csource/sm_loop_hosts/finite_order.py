"""Match an unpolarized, infrared-finite two-body project to a physical ordering."""

# Number of external spin and color states of each species in these
# model-1 exports. A neutrino or antineutrino has one physical helicity.
STATES = {"h": 1, "A": 2, "Z": 3, "G": 16, "W+": 3, "W-": 3}
CONJUGATE = {"h": "h", "A": "A", "G": "G", "Z": "Z", "W+": "W-", "W-": "W+"}
for particle in ("ne", "nm", "nl", "e", "m", "l"):
    anti = particle.capitalize()
    STATES[particle] = STATES[anti] = 1 if particle.startswith("n") else 2
    CONJUGATE[particle], CONJUGATE[anti] = anti, particle


def beam_states(legs):
    return STATES[legs[0]] * STATES[legs[1]]


def reorder(data, requested):
    """Leave the seed project intact and return the host's physical settings."""
    if (data.get("status") != "available" or data.get("incoming_count") != 2
            or data.get("radiation") or data.get("weight") not in
            ("loop squared", "Born + 2 Re(Born* virtual)")):
        raise ValueError("--physical-order requires finite unpolarized two-body scattering")
    if "finite_order" in data:
        raise ValueError("Specify the physical order on the original export")
    target = list(requested)
    legs, masses = data["legs"], data["masses"]
    if len(target) != 4 or any(x not in STATES for x in legs+target):
        raise ValueError("Expected four supported physical labels with the two beams first")
    if target == legs:
        return data

    # CPT exchanges the initial and final PAIRS and conjugates their
    # charges. Swapping one pair changes the sign of the CM cosine.
    # Flux and the final-state divisor use the requested masses and labels.
    for reverse in (False, True):
        order = [2, 3, 0, 1] if reverse else [0, 1, 2, 3]
        labels = [CONJUGATE[x] for x in legs] if reverse else legs
        for swap_in in (0, 1):
            for swap_out in (0, 1):
                indices = [order[i ^ (swap_in if i < 2 else swap_out)] for i in range(4)]
                if [labels[i] for i in indices] == target:
                    mapping = dict(source=legs, method="CPT" if reverse else "permutation",
                                   cosine_sign=(-1)**(swap_in + swap_out),
                                   source_states=beam_states(legs), beam_states=beam_states(target))
                    return dict(data, legs=target, masses=[masses[i] for i in indices],
                                finite_order=mapping)

    # Elastic neutrino scattering crosses one member of each pair.
    # CP and reversal of both beam and daughter pairs leave the same
    # unpolarized (single active spin) Born interference. Like signs
    # require reversing one chiral line before the contractions.
    if (data["provider"] in ("neutral_pair","exchange_pair")
            and legs[0] in ("ne","nm","nl") and legs[2] in ("ne","nm","nl")
            and legs[1]==CONJUGATE[legs[0]] and legs[3]==CONJUGATE[legs[2]]
            and sorted(x.lower() for x in target[:2])==sorted(legs[::2])
            and sorted(target[:2])==sorted(target[2:])):
        like = target[0].islower()==target[1].islower()
        if like or legs[0]!=legs[2]:
            sign = 1 if target[0]==target[2] else -1
            return dict(data,legs=target,masses=[0.]*4,
                        finite_order=dict(source=legs,method="neutral_transfer",
                                          like=like,nu_pair_sign=sign))
    # Changing a SINGLE beam into a daughter changes the physical region.
    # The neutral boson providers can sew in that region directly.
    if data["provider"] in {"neutral_boson", "neutral_elastic"} and sorted(legs) == sorted(target):
        mass = dict(zip(legs, masses))
        return dict(data, legs=target, masses=[mass[x] for x in target],
                    channel="".join(target), finite_order=dict(source=legs, method="reconstruct"))
    # In GX -> GY the two gluons carry spacelike transfer. Cross X
    # to its conjugate before comparing with the original outgoing pair.
    if (data["provider"]=="gluon_fusion" and legs[:2]==["G","G"]
            and target[:2].count("G")==target[2:].count("G")==1):
        incoming,outgoing = [x for x in target if x!="G"]
        supported = (incoming in ("A","Z","h") and outgoing in ("A","Z","h") or
                     incoming==outgoing and incoming in ("W+","W-"))
        if supported and sorted([CONJUGATE[incoming],outgoing])==sorted(legs[2:]):
            mass = dict(zip(legs,masses))
            sign = 1 if (target[0]=="G")==(target[2]=="G") else -1
            return dict(data,legs=target,masses=[mass[x] for x in target],
                        channel="G"+incoming+"G"+outgoing,
                        finite_order=dict(source=legs,method="gluon_transfer",
                                          fusion_cosine_sign=sign))
    # In elastic gluon-lepton scattering the two gluons carry spacelike
    # transfer. The fermion and antifermion have the same spin sum.
    if (data["provider"]=="gluon_lepton" and legs[:2]==["G","G"]
            and legs[2] in ("e","m","l") and legs[3]==CONJUGATE[legs[2]]
            and target[:2].count("G")==target[2:].count("G")==1):
        first,last = [x for x in target if x!="G"]
        if first==last and first in legs[2:]:
            mass = dict(zip(legs,masses))
            sign = 1 if target[0]==target[2] else -1
            return dict(data,legs=target,masses=[mass[x] for x in target],
                        finite_order=dict(source=legs,method="spacelike",
                                          gluon_cosine_sign=sign))
    if data["provider"]=="neutrino_boson" and legs[2] in ("ne","nm","nl"):
        # Put the two bosons in their physical order before sewing. The
        # scattering cosine always refers to the incoming and outgoing boson.
        if (legs[3]==CONJUGATE[legs[2]] and
                sum(x in legs[2:] for x in target[:2])==sum(x in legs[2:] for x in target[2:])==1):
            beam,last = [x for x in target if x in legs[2:]]
            bosons = [x for x in target if x not in legs[2:]]
            if beam==last and sorted(bosons)==sorted(legs[:2]):
                mass = dict(zip(legs,masses))
                sign = 1 if (target[0]==beam)==(target[2]==beam) else -1
                return dict(data,legs=target,masses=[mass[x] for x in target],
                            finite_order=dict(source=legs,method="transfer",bosons="".join(bosons),
                                              anti=beam!=legs[2],transfer_cosine_sign=sign))
    raise ValueError("No finite provider for this physical order of " + " ".join(legs))
