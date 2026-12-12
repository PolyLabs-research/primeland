"""Finite-population controls. Normalise adjacent probability ratios at a mode."""
from math import fsum
from itertools import accumulate


def normal(lo, hi, mode, ratio):
    assert lo <= mode <= hi
    left, right = [], []
    v = 1.
    for i in range(mode-1,lo-1,-1):
        v /= ratio(i)
        if v < 1e-30:
            break
        left.append(v)
    v = 1.
    for i in range(mode,hi):
        v *= ratio(i)
        if v < 1e-30:
            break
        right.append(v)
    values = left[::-1]+[1.]+right
    total = fsum(values)
    return mode-len(left),[v/total for v in values]


def hypergeom(h, live, k):
    """Count among k distinct draws from h positions of which live are occupied."""
    a, b = max(0,k+live-h), min(k,live)
    mode = (k+1)*(live+1)//(h+2)
    return normal(a,b,mode,lambda i: (live-i)*(k-i)/((i+1)*(h-live-k+i+1)))


def cutoff(h, live, k, upper):
    start,pmf = hypergeom(h,live,k)
    seq = pmf[::-1] if upper else pmf
    for j,s in enumerate(accumulate(seq)):
        if s > .01:
            if not j and ((upper and start+len(pmf)-1 == min(k,live)) or
                          (not upper and start == max(0,k+live-h))):
                return None, None
            edge = start+len(pmf)-j if upper else start+j-1
            prob = fsum(seq[:j])
            assert abs(s-.01)>1e-12 and abs(prob-.01)>1e-12
            return edge,prob
    raise AssertionError


def condition(q, live, cutoff, upper):
    """Function of m giving Pr(X_m>=cutoff) or Pr(X_m<=cutoff).

    X_m counts hits by draw m. The number of draws before hit t+1
    has mass proportional to choose(i,t) choose(q-1-i,live-t-1).
    """
    t = cutoff-1 if upper else cutoff
    if t<0 or t>=live:
        return lambda m: float((t<0)==upper)
    assert live>=2
    mode = min(q-live+t, q*t//(live-1))
    lo, values = normal(t,q-live+t,mode,
                        lambda i: (i+1)*(q-i-live+t)/((i+1-t)*(q-i-1)))
    if upper:
        cdf=[0.]+list(accumulate(values))
    else:
        cdf=list(accumulate(reversed(values)))[::-1]+[0.]
    def tail(m):
        if m<=lo:
            return float(not upper)
        if m>=lo+len(values):
            return float(upper)
        return min(1.,cdf[m-lo])
    return tail


def controls(p,q,a,b,k,p_hist,edge,upper):
    # Every p mask is counted once. For a global uniform start p and q
    # residues are independent. Randomising q makes each requested subset
    # of m distinct q coordinates a simple sample of size m.
    tail = condition(q,b,edge,upper)
    turns,remain=divmod(k,p)
    lo,pmf=hypergeom(p,a,remain)
    local=fsum(mass*tail(turns*a+lo+i) for i,mass in enumerate(pmf))
    fixed=fsum(n*tail(m) for m,n in p_hist.items())/p
    return local,fixed
