from math import isqrt
from random import Random
from cases import jobs
from follow import follow
from laws import cutoff


def locations():
    used={r for group in (jobs(),follow()) for row in group for r in row[3:5]}
    rng=Random(532849209528)
    def take(x):
        x|=1
        while x in used or any(x%f==0 for f in range(3,isqrt(x)+1,2)):
            x+=2
        used.add(x)
        return x
    i=2000
    for e in (8,9,10):
        for j in range(8):
            p=take(isqrt(10**e)*(63+4*j)//100)
            q=take(10**e//p)
            for kind in ('SS','SN','NS'):
                while True:
                    n=rng.randrange(1,p*q)
                    if all(pow(n,(m-1)//2,m)==(1 if c=='S' else m-1) for m,c in zip((p,q),kind)):
                        break
                length=((p+(1 if kind[0]=='S' else -1))//2)*((q+(1 if kind[1]=='S' else -1))//2)
                low,high=(cutoff(p*q,length,p,up)[0] for up in (False,True))
                yield i,e,p,q,kind,n,low,high
                i+=1


if __name__=='__main__':
    for row in locations():
        print(*row)
