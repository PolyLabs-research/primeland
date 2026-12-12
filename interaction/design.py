"""Prime lists and data access. No observed outcomes enter selection."""
import csv
from math import isqrt, gcd
from pathlib import Path

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'constant'
CUTS=[2**k for k in range(10)]
RATIOS=[105,160,240,540]
FIELDS=['p','q','band','target100','whole']+[f'b{b}' for b in CUTS]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def prime(r):
    return r>=3 and r%2 and all(r%a for a in range(3,isqrt(r)+1,2))


def populations():
    return read(OLD/'population.csv')+read(OLD/'additional.csv')


def design():
    used={int(row[k]) for row in populations() for k in ('p','q')}
    def pick(t):
        z=t+1
        while z in used or not prime(z):
            z+=1
        used.add(z)
        return z
    def axis(t,n):
        return [pick(t) for _ in range(n)]
    out={}
    for name,l,n,h,m in [('map',2000,32,2400,96),('test',3200,24,4000,64)]:
        left,right=axis(l,n),axis(h,m)
        assert max(left)<min(right)
        out[name]=[(p,q,0,0) for p in left for q in right]
    panel=[]
    for b in range(10,16):
        for i in range(24):
            p=pick((2**b)*(120+i)//120)
            for t in RATIOS:
                q=pick(t*p//100)
                panel.append((p,q,b,t))
    out['scale']=panel
    return out


def primitive(n):
    return [(a,b) for b in range(1,n+1) for a in range(1,b+1) if gcd(a,b)==1]
