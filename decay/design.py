"""Deterministic fresh prime pairs and independent residue choices within classes."""
import csv
import hashlib
import math
from functools import cache
from pathlib import Path

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'limits'
RATIOS=(118,160,230,541)
SCALES=range(9,15)
SIGNS=('SS','SN','NS','NN')
FIELDS='band ratio block p q class draw N u v'.split()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


@cache
def prime(n):
    return n>2 and n%2==1 and all(n%i for i in range(3,math.isqrt(n)+1,2))


def pick(size,*key):
    # Discard the incomplete final block of digests to avoid reduction bias.
    token='/'.join(map(str,('primeland-decay-v1',*key)))
    k=0
    while True:
        h=int.from_bytes(hashlib.sha256(f'{token}/{k}'.encode()).digest(),'big')
        if h<2**256-(2**256)%size:
            return h%size
        k+=1


def nearest(num,den,res):
    # Sorted by distance from num/den, breaking ties downwards.
    lo=res+8*((num-den*res)//(8*den))
    hi=lo+8
    while True:
        if num-lo*den<=hi*den-num:
            yield lo
            lo-=8
        else:
            yield hi
            hi+=8


def new_pair(e,r,k,used):
    goal=10**e
    # Jitter the target p by up to 0.9%, matched across scales.
    f=1000000+pick(18001,'offset',r,k)-9000
    centre=math.isqrt(goal*100*f*f//r)
    for p in nearest(centre,1000000,1+2*(k//4)):
        if abs(p*1000000-centre)*10>centre:
            raise ValueError(('no pair',e,r,k))
        if p in used or not prime(p):
            continue
        for q in nearest(r*p,100,1+2*(k%4)):
            if 1000*abs(100*q-r*p)>r*p:
                break
            if q not in used and prime(q) and 25*abs(p*q-goal)<=goal:
                return p,q


def pairs():
    used={int(row[s]) for file in ('moments.csv','repeat.csv')
          for row in read(BASE/file) for s in ('p','q')}
    for e in SCALES:
        for r in RATIOS:
            for k in (range(16) if e<14 else (0,6,9,15)):
                p,q=new_pair(e,r,k,used)
                assert p<q<=2**25 and p%8==1+2*(k//4) and q%8==1+2*(k%4)
                assert 1000*abs(100*q-r*p)<=r*p and 25*abs(p*q-10**e)<=10**e
                assert p not in used and q not in used
                used.update((p,q))
                yield e,r,k,p,q


@cache
def seed(p,s):
    if s=='S':
        return 1
    return next(z for z in range(2,p) if pow(z,(p-1)//2,p)==p-1)


def choices(pair):
    e,r,k,p,q=pair
    for sign in SIGNS:
        for j in range(16 if e<14 else 8):
            u,v=(1+pick((t-1)//2,e,r,k,sign,j,t) for t in (p,q))
            a=seed(p,sign[0])*pow(u,-2,p)%p
            b=seed(q,sign[1])*pow(v,-2,q)%q
            n=a+p*((b-a)*pow(p,-1,q)%q)
            assert 0<n<p*q and math.gcd(n,p*q)==1
            assert sign==''.join('S' if pow(n,(z-1)//2,z)==1 else 'N' for z in (p,q))
            yield (*pair,sign,j,n,u,v)


def write(file):
    with file.open('x') as stream:
        out=csv.writer(stream,lineterminator='\n')
        out.writerow(FIELDS)
        for pair in pairs():
            out.writerows(choices(pair))


if __name__=='__main__':
    grids=list(pairs())
    print(len(grids),'pairs')
    for e in SCALES:
        g=[row for row in grids if row[0]==e]
        print(e,len(g),'worst ratio and size differences (%)',
              max(100*abs(q*100/(r*p)-1) for _,r,k,p,q in g),
              max(100*abs(p*q/10**e-1) for _,r,k,p,q in g))
    print('cases',sum(len(list(choices(g))) for g in grids))
