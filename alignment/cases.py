"""Fresh prime pairs and residues. Share the preceding study's tail cutoffs."""
from pathlib import Path
from random import Random
from math import isqrt
import sys
ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'tails'))
from laws import cutoff


def jobs():
    used=set()
    for filename,indices in [('inputs.txt',(3,4)),('fresh.txt',(3,4)),('locations.txt',(2,3))]:
        for line in (ROOT.parent/'tails'/filename).read_text().splitlines():
            used.update(int(line.split()[i]) for i in indices)
    def new_prime(start):
        x=start|1
        while x in used or any(x%i==0 for i in range(3,isqrt(x)+1,2)):
            x+=2
        used.add(x)
        return x
    rng=Random(266421960444)
    i=0
    for e in (8,9,10):
        for j in range(8):
            p=new_prime(isqrt(10**e)*(60+4*j)//100)
            q=new_prime(10**e//p)
            for kind in ('SS','SN','NS'):
                while True:
                    n=rng.randrange(1,p*q)
                    if all(pow(n,(r-1)//2,r)==(1 if c=='S' else r-1) for r,c in zip((p,q),kind)):
                        break
                length=((p+(1 if kind[0]=='S' else -1))//2)*((q+(1 if kind[1]=='S' else -1))//2)
                low,high=(cutoff(p*q,length,p,up)[0] for up in (False,True))
                yield i,e,p,q,kind,n,low,high
                i+=1


if __name__=='__main__':
    for row in jobs():
        print(*row)
