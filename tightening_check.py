"""Independent diagnostics for the centred rank argument. No floats enter the proof."""
import csv
import json
from cmath import exp
from collections import defaultdict, Counter
from fractions import Fraction as F
from math import gcd, pi, log, sqrt, prod, cos
from periods import ROOT, factor, primitive

EPS = 1e-9


def local_rows():
    """Rebuild the angle means directly over the whole unit group."""
    with (ROOT/'tightening_local.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    expected = {'S'+str(n) for n in range(3,600,2) if len(list(factor(n)))==1}
    expected |= {'N'+str(n) for n in range(3,600,2) if list(factor(n))==[(n,1)]}
    expected.add('S729')
    for row in rows:
        label = row['label']
        expected.remove(label)
        n = int(label[1:])
        p = int(row['p'])
        sq = label[0]=='S'
        units = [a for a in range(1,n) if gcd(n,a)==1]
        z = 1 if sq else next(i for i in units if pow(i,(p-1)//2,p)!=1)
        pts = {(u+z*pow(u,-1,n))*pow(2,-1,n)%n for u in units}
        m = len(pts)
        cs = [cos(2*pi*i/n) for i in range(n)]
        us = [sum(cs[u*t%n] for t in pts)/m for u in units]
        if sq:
            mean = sum(abs(cs[u]) for u in units)/len(units)
            signed = sum(a if cs[u]>0 else -a for u,a in zip(units,us))/len(units)
            single = sum(abs(cs[u]-a) for u,a in zip(units,us))/len(units)
            assert abs(signed)/mean <= float(F(row['rho']))+EPS
            # The stored single is a lower bound relative to the interval mean.
            assert abs(single/mean-float(F(row['single']))) < 0.0001
            base = 1/(sqrt(2*m)*mean)
            kappa = (p+1)/p/(2 if n==p else 1)
        else:
            base = len(units)/(m*sum(map(abs,us)))
            kappa = (p+3)/(2*p)
        assert n**.25*base <= float(F(row['x']))+EPS
        assert n**.30*base*sqrt(kappa) <= float(F(row['y']))+EPS
    assert not expected
    return len(rows)


def harmonic_check(m):
    roots = [exp(2j*pi*i/m) for i in range(m)]
    hist = Counter(x*x%m for x in range(m))
    groups = defaultdict(list)
    for n in range(1,m):
        if gcd(n,m)>1:
            continue
        sq,ns = [],[]
        for p,e in factor(m):
            if pow(n,(p-1)//2,p)==1:
                sq.append(p**e)
            else:
                ns.append(p)
        if prod(sq)*prod(ns)!=m or not any(s not in (3,9) for s in sq):
            continue
        pts = [x for x in range(m) if hist[(x*x-n)%m]]
        word = tuple(hist[(x*x-n)%m] for x in pts)
        lowest = min(w & -w for w in word)
        mark = [int(w & -w == lowest) for w in word]
        L,M = len(pts),sum(mark)
        delta = [k/M-1/L for k in mark]
        mid = [(i+.5)/L-x/m for i,x in enumerate(pts)]
        f = [v-sum(mid)/L for v in mid]
        # Integrate the squared sawtooth over each gap, including the wrap.
        gaps = [(pts[(i+1)%L]-x)%m/m for i,x in enumerate(pts)]
        energy = sum(((v+.5/L)**3-(v+.5/L-g)**3)/3 for v,g in zip(f,gaps))
        assert abs(energy-sum(v*v for v in f)/L-1/(12*L**2)) < EPS
        U,D = [],[]
        for h in range(m):
            a = [roots[x*h%m] for x in pts]
            U.append(sum(a)/L)
            D.append(sum(u*d for u,d in zip(a,delta)))
        c = [0j]+[U[-h]*(.5+1/(roots[h]-1))/m for h in range(1,m)]
        linear = 2j*pi*sum(c[h]*D[(1+h)%m] for h in range(1,m))
        direct = sum(w*roots[x]*exp(2j*pi*y) for x,w,y in zip(pts,delta,f))
        assert abs(linear-2j*pi*sum(w*roots[x]*y for x,w,y in zip(pts,delta,f)))<EPS
        early = primitive(word)<L
        assert not early or abs(direct)<EPS
        groups[tuple(sq),tuple(ns),L,M].append((energy, abs(linear),
            abs(direct-D[1]-linear), early, U,D))
    for (sq,ns,L,M), group in groups.items():
        kappa = prod((p+3)/(2*p) if p in ns else (p+1)/p/(2 if e==1 else 1)
                     for p,e in factor(m))
        W = log(m)
        bound = W+1+sum(log(p)/(p-1) for p,e in factor(m))
        energy, linear, rem = (sum(col)/len(group) for col in list(zip(*group))[:3])
        assert energy <= kappa/(12*L)+EPS
        assert linear <= 3/sqrt(2)*bound*sqrt((1/M-1/L)/L)+EPS
        assert rem <= min(4*(1-M/L)*W*bound/L, pi*pi*kappa/6*max(1,L/M-1)/L)+EPS
        for col, norm in [(4,1/L),(5,1/M-1/L)]:
            harmonic = sum(sum(abs(v[col][h])**2 for v in group)/h for h in range(1,m//2+1))
            assert harmonic/len(group) <= bound*norm+EPS
    return len(groups), sum(map(len,groups.values())), sum(v[3] for g in groups.values() for v in g)


if __name__=='__main__':
    assert __debug__
    checks = [harmonic_check(m) for m in range(3,152,2)]
    report = dict(local_rows=local_rows(), limit=151)
    report.update(zip(('choices','lists','early'), map(sum, zip(*checks))))
    print(report)
    (ROOT/'tightening_check.json').write_text(json.dumps(report,indent=2)+'\n')
