"""Repeat the ratio contrast without changing p or its local product."""
from cases import ROOT,cutoff,jobs
from math import isqrt
from random import Random


def fixed():
    used={r for row in jobs() for r in row[2:4]}
    for name,k in [('tails/inputs',3),('tails/fresh',3),('tails/locations',2),
                   ('alignment/inputs',2),('scale/inputs',2)]:
        for row in (ROOT.parent/(name+'.txt')).read_text().splitlines():
            used.update(map(int,row.split()[k:k+2]))
    def prime(x):
        x|=1
        while x in used or any(x%i==0 for i in range(3,isqrt(x)+1,2)):
            x+=2
        used.add(x)
        return x
    rng=Random(36900409978536)
    def residue(r,s):
        while True:
            x=rng.randrange(1,r)
            if pow(x,(r-1)//2,r)==(1 if s=='S' else r-1):
                return x
    cases=[]
    for j in range(8):
        p=prime(96500+1000*j)
        inputs=[(kind,residue(p,kind[0])) for kind in ('SS','SN','NS')]
        for f in (95,80,63,50,40):
            q=prime(p*10000//(f*f))
            for kind,x in inputs:
                y=residue(q,kind[1])
                n=x+p*((y-x)*pow(p,-1,q)%q)
                assert n%p==x and n%q==y
                a,b=((r+(1 if s=='S' else -1))//2 for r,s in zip((p,q),kind))
                low,high=(cutoff(p*q,a*b,p,up)[0] for up in (False,True))
                cases.append((len(cases),len(str(p*q))-1,p,q,kind,n,low,high))
    rng.shuffle(cases)
    return cases


if __name__=='__main__':
    from models import predictions
    cases=fixed()
    (ROOT/'fixed.txt').write_text(''.join(' '.join(map(str,c))+'\n' for c in cases))
    (ROOT/'fixed-predictions.csv').write_text(predictions(cases))
