"""Distinct neutral elastic scattering reactions, in model-1 family order."""


def channels():
    for nu in ('ne','nm','nl'):
        for field in ('m','l','e',*'udcstb'):
            if field == nu[1]:
                continue
            for n in (nu, nu.capitalize()):
                for f in (field.upper(), field):
                    yield (n,f,n,f)
