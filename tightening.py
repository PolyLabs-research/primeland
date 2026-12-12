"""Exact local and product bounds for tightening.md. Standard library only."""
from fractions import Fraction as F
from itertools import combinations
from math import prod, gcd, factorial
from pathlib import Path
from typing import NamedTuple
import csv

ROOT = Path(__file__).resolve().parent
SCALE = 10**9
PI_LO, PI_HI = F(314159, 100000), F(314160, 100000)


def atan_bound(q, terms):
    return sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(terms))


def check_pi():
    # Machin's identity and alternating partial sums.
    assert PI_LO < 16*atan_bound(5, 6)-4*atan_bound(239, 3)
    assert PI_HI > 16*atan_bound(5, 7)-4*atan_bound(239, 2)


def upper_root(x, k):
    """Smallest multiple of 1/100000 with kth power at least x."""
    a, b = 0, 1
    while F(b, 100000)**k < x:
        b *= 2
    while a+1 < b:
        i = (a+b)//2
        if F(i, 100000)**k < x:
            a = i
        else:
            b = i
    return F(b, 100000)


def cos_sum(angle, degree):
    return sum((-1)**(j//2)*angle**j/factorial(j) for j in range(0,degree+1,2))


def cosine(m, x):
    # Endpoints in units of 1/SCALE. Reduce to [0, pi/2] by reflection.
    if 2*x > m:
        x = m-x
    t = F(min(4*x, 2*m-4*x), 2*m)
    lo = (SCALE*cos_sum(t*PI_HI,14))//1
    hi = -((-SCALE*cos_sum(t*PI_LO,12))//1)
    assert 0 < lo <= hi
    return (lo,hi) if 4*x < m else (-hi,-lo)


class Entry(NamedTuple):
    p: int
    label: str
    v: F    # local length / marker count
    rho: F  # upper bound on signed correlation ratio
    x: F    # linear factor including P^(1/4)
    y: F    # remainder factor including P^(3/10)
    single: F  # optional stronger lower bound on the signal fraction


def table(p, e):
    m = p**e
    squares = {x*x % m for x in range(m)}
    trig = [cosine(m,x) for x in range(m)]
    units = [u for u in range(1,m//2+1) if gcd(u,m)==1]
    for ns in ([False,True] if e==1 else [False]):
        n = next(i for i in range(2,p) if i not in squares) if ns else 1
        support = [x for x in range(m) if (x*x-n)%m in squares]
        size = len(support)
        # Work in the circle where the reference square roots are +1 and -1.
        d = low = upper = absolute = 0
        for u in units:
            a,b = trig[u]
            lo = hi = 0
            for x in support:
                v,w = trig[u*x % m]
                lo += v
                hi += w
            if ns:
                d += max(lo,-hi,0)
            else:
                d += max(a,-b)
                low += lo if a>0 else -hi
                upper += hi if a>0 else -lo
                absolute += max(0, a*size-hi, lo-b*size)
        if ns:
            # d is the sum of absolute unnormalised nonsquare coefficients.
            assert d > 0
            base = F(len(units)*SCALE,d)
            kappa = F(p+3,2*p)
            v,rho,single = F(1),F(1),F(0)
        else:
            mean = F(d,len(units)*SCALE)
            base_squared = 1/(2*size*mean**2)
            base = upper_root(base_squared,2)
            kappa = F(p+1,p*(2 if e==1 else 1))
            v = F(size,2)
            rho = F(1) if size==2 else F(max(abs(low),abs(upper)),d*size)
            # The absolute signal average divided by the same *lower* mean.
            single = F(absolute,d*size)
        x = upper_root(m*base**4,4)
        y = upper_root(m**3*base**10*kappa**5,10)
        yield Entry(p, ('N' if ns else 'S')+str(m), v,rho,x,y,single)


def local_entries():
    primes = [p for p in range(3,600,2) if all(p%r for r in range(2,p))]
    for p in primes:
        e = 1
        while p**e < 600 or p**e == 729:
            yield from table(p,e)
            e += 1


def tail():
    # For q >= 600, the fourth-moment bound suffices.
    assert 24**2 < 600
    assert (24*F(603,1200))**5 < 600**2
    # For P >= 600 use d >= 3/5, A >= P/c. At 3 include 729 in the table.
    assert 2/PI_HI-PI_HI/400 > F(3,5)
    for p, m, c in [(3,2187,14), (5,600,5)]:
        b2 = F(c,2)/F(3,5)**2
        x = upper_root(b2**2/m,4)
        y = upper_root((b2*F(p+1,p))**5/m**2,10)
        rho = upper_root(F(p*c,(p-1)*m)/F(3,5)**2,2)
        # p=0 denotes an arbitrary prime >=5. v=0 denotes an unknown large v.
        yield Entry(3 if p==3 else 0,'tail'+str(p), F(0),rho,x,y,F(0))


def verify():
    check_pi()
    entries = list(local_entries())
    with (ROOT/'tightening_local.csv').open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(Entry._fields)
        writer.writerows(entries)
    assert len(entries)==230 and len({t.label for t in entries})==230
    entries.extend(list(tail()))
    peaks = {}
    for t in entries:
        x,y = peaks.get(t.p,(F(1),F(1)))
        peaks[t.p] = max(x,t.x), max(y,t.y)
    assert peaks[0]==(1,1)
    X,Y = [prod(a) for a in zip(*peaks.values())]
    print('Local entries',len(entries)-2,'envelopes',float(X),float(Y))
    active = [t for t in entries if t.v!=1]
    assert all(0<=t.rho<1 for t in active)
    out = {'small':[], 'large':[], 'multiple':[]}
    for a in active:
        x,y = peaks[a.p]
        gap = max(1-a.rho,a.single)
        root = upper_root(1-1/a.v,2) if a.v else F(1)
        cat = 'small' if 0<a.v<=5 else 'large'
        out[cat].append((X*a.x/x*root/gap,Y*a.y/y/gap,a.label))
    # Any two active components suffice. Two distinct large primes can both use tail5.
    generic, = [a for a in active if a.p==0]
    for a,b in combinations(active+[generic],2):
        if a.p==b.p and a.p!=0:
            continue
        x,y = peaks[a.p]
        u,v = peaks[b.p]
        gap = 1-a.rho*b.rho
        out['multiple'].append((X*a.x*b.x/(x*u*gap),Y*a.y*b.y/(y*v*gap),a.label+' '+b.label))
    for cat,rows in out.items():
        for i in [0,1]:
            worst = max(rows,key=lambda row:row[i])
            print(cat,'XY'[i],float(worst[i]),worst[2])
    for cat, rows in out.items():
        caps = (F('4.5'), F('4.5')) if cat=='small' else (F('3.9'), F('3.4'))
        assert all(x<=caps[0] and y<=caps[1] for x,y,_ in rows)
    # Bound the two ratios at H = 10^10. The log/H^a terms decrease thereafter.
    assert F(2)**2*F(9,8)*F(6,5)**2 < F('2.55')**2
    assert 4*PI_HI**2/6*F(6,5) < F('2.82')**2
    assert (PI_HI**2/6)**2 * 5 * F(4,3)*F(6,5) < 5**2
    # 2 < log(10) < 2.31, and log(3), log(5), log(7) < 1.1, 1.61, 1.95.
    for base, upper in [(10,'2.31'),(3,'1.1'),(5,'1.61'),(7,'1.95')]:
        assert sum(F(upper)**j/factorial(j) for j in range(16)) > base
    assert sum((F(1,p-1)-F(1,10))*F(logp) for p,logp in
               [(3,'1.1'),(5,'1.61'),(7,'1.95')]) < 1
    assert 316**4 < 10**10
    j = F('23.1')*F('2.55')/316
    small = F('4.5')*(j+F(5,1000))
    other = F('3.9')*j+F('3.4')*F('2.82')*F('23.1')/1000
    assert small < F('0.862') and other < F('0.949')
    print('Error/signal upper bounds:', small, other)
    return out


if __name__=='__main__':
    assert __debug__
    verify()
