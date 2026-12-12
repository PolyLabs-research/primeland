"""Independent checks of the local, tensor and population calculations."""
import sys
from fractions import Fraction as F
from tempfile import TemporaryDirectory
from pathlib import Path
from diagonal import chars,kernel,prime,form,check as diagonal_check
from study import (execute,compile_engine,average,unpack,finite,bounds,audit,integrity,HERE)

def algebra(r):
    h=chars(r)
    shifts=list(range(1,r))
    v=kernel(r)
    H=[0]*r
    T=[0]*r
    for x in shifts:
        T[x*x%r]+=h[(1+x)%r]
        for y in shifts:
            H[x*y%r]+=h[(1+x)%r]*h[(1+y)%r]
    for z in shifts:
        assert v[z]==H[z]+2*T[z]+(z==1)
    m=r-1
    centered=[m*a-1-h[x] for x,a in enumerate(H)]
    for a in shifts:
        rhs=m*(a==1)-1-h[a]
        assert sum(h[(1+x)%r]*h[(1+a*x)%r] for x in shifts)==rhs+(a==1)
        assert sum(centered[x]*centered[a*x%r] for x in shifts)==r*r*m*rhs
    # Check the supplementary diagonal formula with the cross term isolated.
    C=sum(T[x]*H[x] for x in shifts)
    assert sum(x*x for x in v[1:])==r*r+2*r-13-6*h[-1]+4*h[2]+4*C
    # Two independent double sums, with the omitted lines restored.
    raw=target=greene=0
    for t in range(r):
        for x in range(r):
            raw+=h[(1+t)*x*(1+x)*(x+t*t)%r]
            z=t*x*(1-t)*(1-x)
            target+=h[z*(t+x)%r]
            greene+=h[z*(1+t*x)%r]
    a,b=form(r)
    assert C-1==raw==target-r==2*(a*a-2*b*b)
    assert greene==h[-1]*target
    assert sum(y*y for y in H)==r*r-2*r-2
    assert sum(y*y for y in T)==r-3-h[-1]
    assert H[1]==-h[-1] and T[1]==h[2]


def masks(r):
    h=chars(r)
    return [[int(h[(x*x-n)%r]!=-1) for x in range(r)] for n in range(1,r)]


def exhaustive(p,q):
    # Walk the full pq cycle at each of the (p-1)(q-1) choices of N.
    # Obtain the predictor from the sliding long window, without correlations.
    aa,bb=masks(p),masks(q)
    total=[0]*4
    for b in bb:
        B=sum(b)
        T=sum(sum(b[(y+i)%q] for i in range(p))**2 for y in range(q))
        for a in aa:
            A=sum(a)
            x=sum(a[i]*b[i] for i in range(p))
            second=0
            for t in range(p*q):
                second+=x*x
                x+=a[t%p]*(b[(t+p)%q]-b[t%q])
            z=(p-1)*(second-p*A*B)-A*(A-1)*(T-p*B)
            total[2*(A<p/2)+(B<q/2)]+=z*z
    return [F(4*t,(p-1)*(q-1)*(p*q*(p-1))**2) for t in total]


def reference(p,q):
    # Full local dot products from bit rotations, without primitive roots,
    # transforms, symmetry of the final double sum or the C++ accumulator.
    def local(r):
        v=kernel(r)
        nonres=chars(r).index(-1)
        out=[]
        for n in (1,nonres):
            u=[0]+[v[4*n*pow(d,-2,r)%r] for d in range(1,r)]
            out.append([sum(u[i]*u[t*i%r] for i in range(1,(r+1)//2)) for t in range(r)])
        return out
    a,b=local(p),local(q)
    sums=[0]*4
    for d in range(1,p):
        j,k=pow(d,-1,p),pow(d,-1,q)
        for e in range(1,p):
            x,y=e*j%p,e*k%q
            for i in range(4):
                sums[i]+=(p-d)*(p-e)*a[i//2][x]*b[i%2][y]
    return sums


def test_engine(exe):
    primes=[p for p in range(3,32,2) if prime(p)]
    small=[(0,0,p,q,1) for p in primes for q in primes if p<q]
    more=[(0,0,p,q,1) for p,q in [(41,43),(53,127),(103,211),(127,131),(257,523)]]
    cases=small+more
    lines=execute(exe,cases)
    count=0
    for row in unpack(lines,cases):
        _,_,p,q,ps,pn,qs,qn,*sums=row
        assert reference(p,q)==sums
        m,classes=average(p,q,sums)
        if q<=31:
            assert exhaustive(p,q)==classes
            count+=(p-1)*(q-1)
        lo,hi=bounds(p,q,ps+pn,qs+qn)
        assert lo<=m<=hi
        # The fair-bit factor is also the squared projected weight.
        z=0
        for d in range(1,p):
            for e in range(1,p):
                A=(d==e)+(d+e==p)-F(2,p-1)
                B=(d==e)+(d+e==q)-F(2,q-1)
                z+=(p-d)*(p-e)*A*B
        assert z==finite(p,q)[1]
    print(count,'direct product remainders and',len(cases),'covariance comparisons passed')


def check(sanitize):
    integrity()
    fields=[r for r in range(3,258,2) if prime(r)]
    for r in fields:
        algebra(r)
    print(len(fields),'local identities passed')
    with TemporaryDirectory() as tmp:
        test_engine(compile_engine(Path(tmp),sanitize))


if __name__=='__main__':
    assert all(v in ['--sanitize','--diagonal'] for v in sys.argv[1:])
    check('--sanitize' in sys.argv)
    audit(HERE)
    if '--diagonal' in sys.argv:
        diagonal_check(10000)
