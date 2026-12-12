"""Independent direct checks, including partial words and incomplete blocks."""
from math import isqrt
from itertools import accumulate


def examples():
    for i,(p,q,n) in enumerate([(13,17,7),(61,67,39),(71,521,13),(127,1031,1),
                                (137,257,67),(257,509,19),(263,523,31)]):
        yield i,4,p,q,'toy',n,p//4-2,p//4+2


def direct(case):
    _,_,p,q,_,n,low,high=case
    def mask(r):
        squares={i*i%r for i in range(r)}
        return [int((i*i-n)%r in squares) for i in range(r)]
    a,b=mask(p),mask(q)
    cells=[a[i%p]*b[i%q] for i in range(p*q)]
    cells+=cells[:p]
    counts=[sum(cells[i:i+p]) for i in range(p*q)]
    counts.append(counts[0])
    sparse=sum(x<=low for x in counts[:-1])
    dense=sum(x>=high for x in counts[:-1])
    v=[sum((b+b)[i:i+p]) for i in range(q)]
    groups=(q+isqrt(p)-1)//isqrt(p)
    mean=packed=refine=whole=0
    for t in range(p):
        for l in range(0,q,512):
            r=min(l+512,q)
            x=counts[t*q+l:t*q+r+1]
            rise=sum(b>a for a,b in zip(x,x[1:]))
            fall=sum(b<a for a,b in zip(x,x[1:]))
            if x[0]-fall>low and x[0]+rise<high:
                assert low<min(x) and max(x)<high
                packed+=r-l
            for j in range(0,r-l,64):
                z=x[j:j+65]
                inc=sum(b>a for a,b in zip(z,z[1:]))
                dec=sum(b<a for a,b in zip(z,z[1:]))
                if z[0]-dec>low and z[0]+inc<high:
                    refine+=len(z)-1
                elif z[0]+inc<=low or z[0]-dec>=high:
                    whole+=len(z)-1
        for j in range(groups):
            l,r=j*q//groups,(j+1)*q//groups
            w=r-l
            seq=v[l:r]
            u=list(accumulate([0]+[abs(x-y) for x,y in zip(seq,seq[1:])]))
            x=counts[t*q+l:t*q+r]
            allowed=False
            for k in range(w):
                distance=sum(abs(u[k]-uk) for uk in u)
                value=2*sum(x)+w*seq[k]-sum(seq)
                assert value-distance<=2*w*x[k]<=value+distance
                allowed |= value-distance<=2*w*low or value+distance>=2*w*high
            if not allowed:
                mean+=w
    return {method:(clear,sparse,dense,whole if method=='refine' else 0) for method,clear in
            [('mean',mean),('packed',packed),('scalar',0),('vector',0),('tiled',0),('refine',refine)]}
