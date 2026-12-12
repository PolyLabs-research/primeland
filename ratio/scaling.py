"""Leading large-p approximation to the two-mask shuffle at fixed q/p."""
from math import sqrt
from statistics import NormalDist

NORMAL=NormalDist()
Z=NORMAL.inv_cdf(.99)


def estimate(p,q,w=64):
    sigma=sqrt(p*(1-p/(2*q))/8)
    z=Z*sqrt(3*p/16)/sigma
    return .5*w*NORMAL.pdf(z)/sigma
