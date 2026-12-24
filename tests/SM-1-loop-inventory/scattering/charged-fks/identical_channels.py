"""Same-charge identical lepton beams, in model order."""


def channels():
    for f in 'eml':
        for x in (f,f.upper()):
            yield (x,x,x,x)
