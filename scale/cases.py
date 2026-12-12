"""Generate six previously unused prime pairs and three product classes per pair."""
from pathlib import Path
from math import isqrt
from random import Random
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'tails'))
from laws import cutoff


def jobs():
    used=set()
    for name,k in [('tails/inputs',3),('tails/fresh',3),('tails/locations',2),('alignment/inputs',2)]:
        for row in (ROOT.parent/(name+'.txt')).read_text().splitlines():
            used.update(map(int,row.split()[k:k+2]))
    def prime(x):
        x|=1
        while x in used or any(x%i==0 for i in range(3,isqrt(x)+1,2)):
            x+=2
        used.add(x)
        return x
    rng=Random(265413535890)
    i=0
    for e in (11,12):
        for f in (95,63,40):
            p=prime(isqrt(10**e)*f//100)
            q=prime(10**e//p)
            for kind in ('SS','SN','NS'):
                while True:
                    n=rng.randrange(1,p*q)
                    if all(pow(n,(r-1)//2,r)==(1 if s=='S' else r-1) for r,s in zip((p,q),kind)):
                        break
                live=((p+(1 if kind[0]=='S' else -1))//2)*((q+(1 if kind[1]=='S' else -1))//2)
                lo,hi=(cutoff(p*q,live,p,up)[0] for up in (False,True))
                yield i,e,p,q,kind,n,lo,hi
                i+=1


if __name__=='__main__':
    for case in jobs():
        print(*case)
