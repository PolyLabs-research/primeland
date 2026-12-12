"""Independent small-window checks, archive comparisons and table audits."""
from fractions import Fraction as F
from math import gcd,isqrt
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from design import design,HERE,OLD,prime,read,populations,CUTS
from model import factor,weights,series,spectrum
from run import integrity,execute,compile_cpp
import bigger

sys.path.append(str(OLD))
from diagonal import kernel,chars


def direct_windows(p,q):
    # Compute mark tests by reduction. No generators or pair correlations.
    def masks(r):
        squares={d*d%r for d in range(r)}
        for n in range(1,r):
            yield (1 if n in squares else -1),[(x*x-n)%r in squares for x in range(r)]
    signed=0
    for sq,b in masks(q):
        B=sum(b)
        Y=sum(sum(b[(u+i)%q] for i in range(p))**2 for u in range(q))
        for sp,a in masks(p):
            A=sum(a)
            n=sum(a[i]*b[i] for i in range(p))
            xx=0
            for t in range(p*q):
                xx+=n*n
                n+=a[t%p]*(b[(t+p)%q]-b[t%q])
            z=(p-1)*(xx-p*A*B)-A*(A-1)*(Y-p*B)
            signed+=sp*sq*z*z
    return F(signed*192*q,(p-1)*(q-1)*(p*q*(p-1))**2*p*p)


def contrasts(r):
    # Binary rotations, then full multiplicative dot products.
    h=chars(r)
    v=kernel(r)
    diff=[0]*r
    for n,s in [(1,1),(h.index(-1),-1)]:
        seq=[0]+[v[4*n*pow(t,-2,r)%r] for t in range(1,r)]
        for k in range(1,r):
            diff[k]+=s*sum(seq[d]*seq[d*k%r] for d in range(1,(r+1)//2))
    return diff


def direct_rays(p,q):
    a,b=contrasts(p),contrasts(q)
    value=[0]*p
    w={}
    for d in range(1,p):
        u,v=pow(d,-1,p),pow(d,-1,q)
        for e in range(1,p):
            g=gcd(d,e)
            i,j=min(d,e)//g,max(d,e)//g
            z=(p-d)*(p-e)
            value[j]+=z*a[e*u%p]*b[e*v%q]
            w[i,j]=w.get((i,j),0)+z
    assert sum(w.values())==(p*(p-1)//2)**2
    local=[0]*p
    for (_,j),x in w.items():
        local[j]+=x*x
    assert all(sum(local[:k+1])==s for k,s in weights(p,p-1))
    return [sum(value)]+[sum(value[:k+1]) for k in CUTS]


def verify_small(sanitize):
    small=[p for p in range(3,32) if prime(p)]
    examples=[(p,q,0,0) for p in small for q in small if p<q]
    extra=[(p,q,0,0) for p,q in [(43,47),(127,313),(257,523),(521,787)]]
    previous=[bigger.original(r) for r in populations() if int(r['p'])<40000]
    sample=[(p,q,0,0) for p,q,*_ in previous]
    with TemporaryDirectory() as tmp:
        exe=compile_cpp(tmp,sanitize)
        answers=list(execute(exe,examples+extra+sample))
        for p,q,_,_,whole,*part in answers[:len(examples+extra)]:
            assert [whole,*part]==direct_rays(p,q)
            if q<=31:
                assert factor(p,q)*whole==direct_windows(p,q)
        for orig,r in zip(previous,answers[len(examples+extra):],strict=True):
            assert r[4]==orig[4]
        print(len(examples),'window comparisons,',len(examples+extra),'direct ratio tests and',len(sample),'archive totals passed')
        select=[r for r in answers if 4100<r[0]<10000]
        fast=bigger.compile_cpp(tmp,sanitize)
        jobs=[(p,q,0,0,None) for p,q,*_ in select]
        for z,r in zip(bigger.execute(fast,jobs),select,strict=True):
            assert z[9:12]==[r[4],r[11],r[14]]
        print(len(select),'cross-checks between the two counters passed')


def audit():
    integrity('plan.sha256','rules.sha256','extension.sha256')
    seen=set()
    for name in design():
        rows=list(series(name))
        primes={t for r in rows for t in r[:2]}
        assert not (primes&seen)
        seen.update(primes)
        for r in read(HERE/(name+'.csv')):
            p,q=int(r['p']),int(r['q'])
            assert prime(p) and prime(q) and p<q
            s=p*(p-1)*(2*p-1)//6
            assert int(r['b1'])%s==0
        print(name,len(rows),'verified')
    for name,gen in [('new',bigger.new),('archive',bigger.archive)]:
        rows=read(HERE/(name+'.csv'))
        for r,(p,q,b,t,v) in zip(rows,gen(),strict=True):
            assert list(r)==bigger.FIELDS
            values=list(map(int,r.values()))
            assert values[:4]==[p,q,b,t] and prime(p) and prime(q) and p<q
            assert values[4:9]==bigger.budget(p)
            if name=='new':
                assert p not in seen and q not in seen
                seen.update((p,q))
            else:
                assert values[9]==v
        print(name,len(rows),'verified')


if __name__=='__main__':
    assert set(sys.argv[1:])<=set(['--small','--sanitize'])
    verify_small('--sanitize' in sys.argv)
    if '--small' not in sys.argv:
        audit()
