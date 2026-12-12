"""Numerical diagnostics for rank.md. The inequalities in the proof are analytic."""
from cmath import exp
from collections import defaultdict
from functools import lru_cache
from math import gcd, prod, pi, sqrt, log
import csv
import json
from periods import ROOT, factor, local, primitive

EPS = 1e-9


@lru_cache(1)
def data(m):
    hist = [0]*m
    for x in range(m):
        hist[x*x % m] += 1
    return hist, [exp(2j*pi*x/m) for x in range(m)]


def check(m, n):
    hist, roots = data(m)
    positions = [x for x in range(m) if hist[(x*x-n) % m]]
    seq = tuple(hist[(x*x-n) % m] for x in positions)
    minimum = min(w & -w for w in seq)
    flags = [int(w & -w == minimum) for w in seq]
    l, k = len(seq), sum(flags)
    assert k < l
    difference = [f/k - 1/l for f in flags]
    a, delta = [], []
    for h in range(m):
        values = [roots[h*x % m] for x in positions]
        a.append(sum(values)/l)
        delta.append(sum(w*z for w,z in zip(difference,values)))

    # The centred primitive of survivor mass minus uniform mass on the full grid.
    f = []
    count = 0
    for x in range(m):
        f.append(count/l-x/m)
        count += int(bool(hist[(x*x-n) % m]))
    centre = sum(f)/m
    f = [y-centre for y in f]
    c = [0j]+[a[-h]/(m*(roots[h]-1)) for h in range(1,m)]
    for x in (0, 1, m//2, m-1):
        assert abs(sum(c[h]*roots[h*x % m] for h in range(m))-f[x]) < EPS
    direct = sum(w*exp(2j*pi*(j/l-centre)) for j,w in enumerate(difference))
    linear = 2j*pi*sum(c[h]*delta[(h+1) % m] for h in range(1,m))
    remainder = direct-delta[1]-linear
    assert abs(remainder) <= 4*pi*pi*max(map(abs,f))**2 + EPS
    direct_linear = 2j*pi*sum(w*roots[x]*f[x] for w,x in zip(difference,positions))
    assert abs(linear-direct_linear) < EPS
    short = primitive(seq)<l
    assert not short or abs(direct)<EPS
    return short, abs(direct), abs(delta[1]), abs(linear), abs(remainder), a, delta


def main():
    assert __debug__
    report = dict(limit=151, profiles=0, lists=0, early=0, fixed_exceptions_checked=0)
    for m in range(3,152,2):
        groups = defaultdict(list)
        fs = list(factor(m))
        for n in range(1,m):
            if gcd(n,m)!=1:
                continue
            sq = [(p,e) for p,e in fs if pow(n,(p-1)//2,p)==1]
            ns = [p for p,e in fs if (p,e) not in sq]
            if prod(p**e for p,e in sq)*prod(ns)!=m or not any(p**e>9 or p in (5,7) for p,e in sq):
                continue
            groups[tuple(sq),tuple(ns)].append(check(m,n))
        for (sq,ns),group in groups.items():
            size = len(group)
            q = prod(ns)
            alpha = prod(p/((p-1)*local(p,e,True)[0]) for p,e in sq)
            beta = prod((p+1)/(p-1)**2 for p in ns)
            for h in range(1,m):
                assert sum(abs(a[h])**2 for *_,a,d in group)/size <= alpha*beta*gcd(h,m)+EPS
                assert sum(abs(d[h])**2 for *_,a,d in group)/size <= 4*beta*gcd(h,q)+EPS
            early, direct, lead, linear, residual = (sum(col) for col in list(zip(*group))[:5])
            tau = prod(e+1 for p,e in fs)
            w = 1+log(m)
            assert lead/size+EPS >= sqrt(beta)/(9*4**len(sq)*6**(len(ns)/2))
            assert linear/size <= pi*sqrt(6*alpha)*beta*tau*w+EPS
            assert residual/size <= pi**2*alpha*beta*tau*w*w+EPS
            report['profiles'] += 1
            report['lists'] += size
            report['early'] += early
    with (ROOT/'fixed_early.csv').open() as f:
        for row in csv.DictReader(f):
            p,q,n,l,d = map(int,row.values())
            assert check(p*q,n)[0]
            report['fixed_exceptions_checked'] += 1
    (ROOT/'rank_check.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)


if __name__ == '__main__':
    main()
