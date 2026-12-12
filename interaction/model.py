"""Exact weights and signed predictions for the four-class interaction."""
from collections import defaultdict
from functools import lru_cache
from math import sqrt,log
from fractions import Fraction as F
from design import HERE,CUTS,FIELDS,design,read


def geometry(stop):
    phi=list(range(stop+1))
    product=[1]*(stop+1)
    for r in range(2,stop+1):
        if r==phi[r]:
            for b in range(r,stop+1,r):
                phi[b]-=phi[b]//r
                product[b]*=1-r
    return phi,product


phi,product=geometry(50000)


def weights(p,limit):
    # Add squared weights over all reduced a/b at a fixed b in one step.
    s=(p*(p-1)*(2*p-1)//6)**2
    yield 1,s
    for b in range(2,limit+1):
        n=(p-1)//b
        t=n*(n+1)
        A=2*n*p*p-p*b*t
        C=b*t*(2*n+1)//3-p*t
        aa=(2*b*b*phi[b]+b*product[b])//6
        s+=phi[b]*A*(A+b*C)+aa*C*C
        yield b,s


@lru_cache(None)
def spectrum(p):
    return {b:s for b,s in weights(p,p-1) if b in CUTS or b==p-1}


def forecast(p,q,cut=64):
    s=spectrum(p)
    total=s[p-1]
    return 3*q*sqrt(total)/(p*p*(p-1)*(q-1)),s[min(p-1,cut)]/total


def factor(p,q):
    return F(3,p**4*q*(p-1)*(q-1))


def series(name):
    data=read(HERE/(name+'.csv'))
    for r,m in zip(data,design()[name],strict=True):
        assert list(r)==FIELDS
        v=list(map(int,r.values()))
        assert tuple(v[:4])==m
        p,q,band,t=m
        scale=float(factor(p,q))*sqrt(p*q)
        yield (p,q,band,t,scale*v[4],*[scale*x for x in v[5:]])


def mse(y,z):
    return sum((u-v)**2 for u,v in zip(y,z,strict=True))/len(y)


def score(y,z):
    return 1-mse(y,z)*len(y)/sum(t*t for t in y)


def rms(y):
    return sqrt(sum(t*t for t in y)/len(y))


def sign(y,z):
    return sum(u*v>0 for u,v in zip(y,z,strict=True))/len(y)


def periodic(train,hold,key):
    groups=defaultdict(list)
    for p,q,_,_,t,*_ in train:
        groups[key(p,q)].append(t)
    means={k:sum(v)/len(v) for k,v in groups.items()}
    return [means.get(key(p,q),0) for p,q,*_ in hold]


def residue_models():
    for m in (3,4,5,7,8,9,12,16,24,30):
        yield 'mod'+str(m),lambda p,q,m=m:(p%m,q%m)
    yield 'mutual square tests',lambda p,q:(pow(p,(q-1)//2,q)==1,pow(q,(p-1)//2,p)==1)
    yield 'square tests and mod8',lambda p,q:(p%8,q%8,pow(p,(q-1)//2,q)==1)


def missing(rows):
    # Mask lower right rectangle. Use earlier columns in each target row
    # and upper rows for the low rank column fit.
    import numpy as np
    ps=sorted({r[0] for r in rows})
    qs=sorted({r[1] for r in rows})
    assert [(p,q) for p,q,*_ in rows]==[(p,q) for p in ps for q in qs]
    i,j=len(ps)//2,2*len(qs)//3
    y=np.array([r[4] for r in rows]).reshape(len(ps),len(qs))
    a,b,c=y[:i,:j],y[:i,j:],y[i:,:j]
    truth=y[i:,j:].ravel()
    out={}
    u,s,vt=np.linalg.svd(a,full_matrices=False)
    for k in (1,2,4,8):
        z=(c@vt[:k].T/s[:k])@(u[:,:k].T@b)
        out[f'rank{k}']=score(truth,z.ravel())
    for k in range(1,25):
        z=np.tile(c[:,-k:],(1,(len(qs)-j+k-1)//k))[:,:len(qs)-j]
        out[f'lag{k}']=score(truth,z.ravel())
    for k in range(2,41):
        z=np.zeros_like(y[i:,j:])
        for l,q in enumerate(qs[j:]):
            idx=[a for a,v in enumerate(qs[:j]) if (q-v)%k==0]
            if idx:
                z[:,l]=np.mean(c[:,idx],axis=1)
        out[f'width{k}']=score(truth,z.ravel())
    out['b64']=score(truth,[r[5+CUTS.index(64)] for r in rows if r[0]>=ps[i] and r[1]>=qs[j]])
    return out
