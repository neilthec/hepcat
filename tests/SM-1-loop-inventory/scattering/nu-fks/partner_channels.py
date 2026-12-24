"""Elastic scattering with the incident neutrino's charged partner."""


def channels():
    for nu in ('ne','nm','nl'):
        for n in (nu,nu.capitalize()):
            for f in (nu[1].upper(),nu[1]):
                yield (n,f,n,f)
