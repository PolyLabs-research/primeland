"""Deterministic inputs. Each scale includes multiple prime pairs and three variable classes."""
from math import isqrt
from pathlib import Path
from random import Random
import csv

HERE = Path(__file__).resolve().parent


def next_prime(n, residue):
    x = n+(residue-n)%8
    while any(x % i == 0 for i in range(3, isqrt(x)+1, 2)):
        x += 8
    return x


def panel():
    rng = Random(250026000100)
    for shape, levels in [('balanced',range(3,13)), ('fixed11',range(3,7))]:
        for e in levels:
            target = 10**e
            pairs = set()
            for index, (rp,rq) in enumerate(((3,3),(7,5),(5,3),(3,7))):
                p = 11 if shape == 'fixed11' else next_prime(isqrt(target)*(70+5*index)//100,rp)
                q = next_prime(max(p+1,target//p),rq)
                while (p,q) in pairs:
                    q = next_prime(q+1,rq)
                pairs.add((p,q))
                h = p*q
                yield shape,e,p,q,'one',1
                for kind, signs in [('SS',(1,1)),('SN',(1,-1)),('NS',(-1,1))]:
                    used = {1}
                    for _ in range(4 if e<=8 else 2 if e<=9 else 1):
                        while True:
                            n = rng.randrange(2,h)
                            if n not in used and all(pow(n,(r-1)//2,r)==s%r for r,s in zip((p,q),signs)):
                                break
                        used.add(n)
                        yield shape,e,p,q,kind,n


def challenge():
    with (HERE.parent/'individual'/'early.csv').open() as f:
        for row in csv.DictReader(f):
            h = int(row['H'])
            p = next(i for i in range(3,isqrt(h)+1,2) if h%i==0)
            q = h//p
            if p>=5 and p<q and all(q%i for i in range(3,isqrt(q)+1,2)):
                yield 'early',0,p,q,'early',int(row['N'])


if __name__ == '__main__':
    for row in [*panel(),*challenge()]:
        print(*row)
