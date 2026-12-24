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

    # Changing a SINGLE beam into a daughter changes the physical region.
    # The neutral boson providers can sew in that region directly.
    if data["provider"] in {"neutral_boson", "neutral_elastic"} and sorted(legs) == sorted(target):
        mass = dict(zip(legs, masses))
        return dict(data, legs=target, masses=[mass[x] for x in target],
                    channel="".join(target), finite_order=dict(source=legs, method="reconstruct"))
    raise ValueError("No finite provider for this physical order of " + " ".join(legs))
