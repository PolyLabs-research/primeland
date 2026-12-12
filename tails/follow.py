from math import isqrt
from random import Random
from cases import jobs


def follow():
    used={v for row in jobs() for v in row[3:5]}
    def take(x):
        x|=1
        while x in used or any(x%f==0 for f in range(3,isqrt(x)+1,2)):
            x+=2
        used.add(x)
        return x

    rng=Random(18128135)
    def unit(p,flag):
        while True:
            v=rng.randrange(1,p)
            if (pow(v,(p-1)//2,p)==1)==(flag=='S'):
                return v
    i=1000
    for e in (8,9,10,12):
        for j in range(8):
            p=take(isqrt(10**e)*(61+4*j)//100)
            q=take(10**e//p)
            for kind in ('SS','SN','NS'):
                b=unit(q,kind[1])
                a1=a2=unit(p,kind[0])
                while a2==a1:
                    a2=unit(p,kind[0])
                for a in (a1,a2):
                    n=b+q*((a-b)*pow(q,-1,p)%p)
                    l=((p+(1 if kind[0]=='S' else -1))//2)*((q+(1 if kind[1]=='S' else -1))//2)
                    yield i,'fresh',e,p,q,kind,n,l,2**18,2026121200+i,1,p
                    i+=1


if __name__=='__main__':
    for row in follow():
        print(*row)
