"""Previously unused prime pairs and residues, with the existing tail cutoffs."""
from math import isqrt
from pathlib import Path
from random import Random
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'tails'))
from laws import cutoff


def panel():
    used=set()
    for filename,k in [('tails/inputs',3),('tails/fresh',3),('tails/locations',2),
                       ('alignment/inputs',2),('scale/inputs',2),('ratio/inputs',2),('ratio/fixed',2),('choose/inputs',2)]:
        for row in (ROOT.parent/(filename+'.txt')).read_text().splitlines():
            used.update(map(int,row.split()[k:k+2]))
    def prime(x):
        x|=1
        while x in used or any(x%i==0 for i in range(3,isqrt(x)+1,2)):
            x+=2
        used.add(x)
        return x
    rng=Random(18195143528865)
    cases=[]
    for e,reps in [(10,2),(11,2),(12,1)]:
        for j in range(reps):
            h=10**e*(1000+4*(2*j-1))//1000
            for f in (95,63,40):
                p=prime(isqrt(h)*f//100)
                q=prime(h//p)
                for kind in ('SS','SN','NS'):
                    while True:
                        n=rng.randrange(1,p*q)
                        if all(pow(n,(r-1)//2,r)==(1 if s=='S' else r-1)
                               for r,s in zip((p,q),kind)):
                            break
                    a,b=((r+(1 if s=='S' else -1))//2 for r,s in zip((p,q),kind))
                    lo,hi=(cutoff(p*q,a*b,p,up)[0] for up in (False,True))
                    assert hi-lo>64
                    cases.append((len(cases),e,p,q,kind,n,lo,hi))
    rng.shuffle(cases)
    return cases


if __name__=='__main__':
    for row in panel():
        print(*row)
