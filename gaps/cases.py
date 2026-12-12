"""Three new prime ratios per scale, outside the main panel."""
from math import isqrt
from pathlib import Path
from random import Random
ROOT=Path(__file__).resolve().parent


def fresh():
    used=set()
    for filename,k in [('tails/inputs',3),('tails/fresh',3),('tails/locations',2),
                       ('alignment/inputs',2),('scale/inputs',2),('ratio/inputs',2),
                       ('ratio/fixed',2),('choose/inputs',2),('stretches/inputs',2),('stretches/repeat',2)]:
        for line in (ROOT.parent/(filename+'.txt')).read_text().splitlines():
            used.update(map(int,line.split()[k:k+2]))
    def prime(x):
        x|=1
        while x in used or any(x%d==0 for d in range(3,isqrt(x)+1,2)):
            x+=2
        used.add(x)
        return x
    gen=Random(21004157256684)
    rows=[]
    for e in (10,):
        h=10**e*1011//1000
        for ratio in (89,69,46):
            p=prime(isqrt(h)*ratio//100)
            q=prime(h//p)
            for kind in ('SS','SN','NS'):
                while True:
                    n=gen.randrange(1,p*q)
                    if all(pow(n,(r-1)//2,r)==(1 if s=='S' else r-1) for r,s in zip((p,q),kind)):
                        break
                rows.append((len(rows),e,p,q,kind,n,0,0))
    gen.shuffle(rows)
    return rows


if __name__=='__main__':
    for row in fresh():
        print(*row)
