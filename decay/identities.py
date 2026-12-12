"""Integer diagnostics for the argument in proof.md. No floating-point characters."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from design import prime,seed,SIGNS


@cache
def legendre(r):
    squares={x*x%r for x in range(r)}
    return [0]+[1 if x in squares else -1 for x in range(1,r)]


def local(r,n):
    h=legendre(r)
    return [1+h[(x*x-n)%r] for x in range(r)]


def corr(a):
    r=len(a)
    bits=sum(int(bool(x))<<i for i,x in enumerate(a))
    return [(bits&((bits<<d)|(bits>>(r-d)))).bit_count() for d in range(r)]


def polynomial_check(r,n):
    # Every even character is eta^2. Verify the exact coefficients of
    # eta(z) for each z separately, simultaneously for all choices of eta.
    w=local(r,n)
    roots=[x for x,m in enumerate(w) if m==1]
    h=legendre(r)
    inv4=pow(4,-1,r)
    live=[i for i in range(r) if w[i]]
    left=[0]*r
    for x in live:
        for y in live:
            if x!=y:
                left[(x-y)**2%r]+=w[x]*w[y]
    jac=[(t-1)**2*pow(t,-1,r)%r for t in range(2,r)]
    right=[0]*r
    for t,j in enumerate(jac,2):
        z=n*inv4*j%r
        s=h[n]*h[t]
        for u,l in enumerate(jac,2):
            right[z*l%r]+=1+s*h[u]
    assert left==right
    # One root of x^2=n against the weighted mask.
    for x in roots:
        mixed=Counter()
        for y in live:
            if x!=y:
                mixed[(x-y)**2%r]+=w[y]
        assert mixed==Counter(n*inv4*j*j%r for j in jac)


def trace_check(r,n):
    h=legendre(r)
    w=local(r,n)
    live=corr(w)
    inv4=pow(4,-1,r)
    sign=1 if h[n]==1 else -1
    assert sum(w)==r-1 and live[0]==(r+sign)//2
    for d in range(1,r):
        cubic=sum(h[t*((t+d*d*inv4-n)**2-d*d*t)%r] for t in range(r))
        product=sum((w[x]-1)*(w[(x+d)%r]-1) for x in range(r))
        assert product+1==cubic and cubic*cubic<=4*r
        if d*d%r==4*n%r:
            assert abs(cubic)==1
        diff=4*live[d]-(r+1 if sign==1 else r-3)
        assert abs(diff-cubic)<=6
        if r>=1024:
            assert 16*diff**2<=81*r


def conditional(p,q,kind):
    # All short remainders of the chosen class for one fixed longer mask.
    a=local(p,seed(p,kind[0]))
    b=local(q,seed(q,kind[1]))
    ca,cb=corr(a),corr(b)
    A,B=ca[0],cb[0]
    a0=F(A*(A-1),p-1)
    # C_delta is the correlation of b(x+p)-b(x), with cyclic indices.
    def diff(d):
        return 2*cb[d%q]-cb[(d-p)%q]-cb[(d+p)%q]
    m=(p+31)//32
    base=sum((p-d)*cb[d] for d in range(1,p))
    mu=F(A*B,q)
    pred=mu+2*a0*F(base,p*q)-mu**2
    assert pred>=F(p,16)
    sum1=sum2=0
    for u in range(1,(p+1)//2):
        weighted=sum((p-d)*ca[u*d%p]*cb[d] for d in range(1,p))
        var=mu+F(2*weighted,p*q)-mu**2
        assert var>0
        delta=var-pred
        sum1+=delta
        sum2+=delta**2
        step=F(m*A*diff(0)+2*sum((m-d)*ca[u*d%p]*diff(d) for d in range(1,m)),p*q)
        assert 0<=step<=4*var
        if p>=1024:
            assert step>=F(m,16) and var>=F(p,2048)
    assert sum1==0
    if p>=1024:
        assert sum2*F(2,p-1)<=F(9*p*p,64*q)
    return (p-1)//2


def all_small_products():
    # Every unit N for every prime pair through 31. Get X by sliding one
    # place at a time. Group conditional means by (q residue, short sign).
    cases=0
    for p in range(3,31,2):
        if not prime(p):
            continue
        for q in range(p+2,32,2):
            if not prime(q):
                continue
            for t in range(1,q):
                b=[int(bool(x)) for x in local(q,t)]
                B=sum(b)
                T=sum(sum(b[(i+j)%q] for i in range(p))**2 for j in range(q))
                sums=Counter()
                for n in range(1,p):
                    a=[int(bool(x)) for x in local(p,n)]
                    A=sum(a)
                    x=sum(a[i]*b[i] for i in range(p))
                    square=0
                    for i in range(p*q):
                        square+=x*x
                        x+=a[i%p]*(b[(i+p)%q]-b[i%q])
                    sums[A]+=square
                    cases+=1
                assert len(sums)==2
                for A,total in sums.items():
                    assert 2*total==(p-1)*p*A*B+A*(A-1)*(T-p*B)
    return cases


def check():
    c=F(9,16)
    assert F(1,2)+F(6,4*32)<=c and F(1,2)*(1+F(1,32))**2<=c
    assert F(4,3)*c**4<F(9,64)
    assert (F(1,2)-2*c/32)/4-4*c**2/32-2*c/(3*32)>F(1,16)
    print(all_small_products(),'exhaustive products through 31')
    fields=[r for r in range(3,132,2) if prime(r)]+[1031,1033]
    for r in fields:
        for char in ('S','N'):
            n=seed(r,char)
            polynomial_check(r,n)
            trace_check(r,n)
    print(2*len(fields),'local masks with exact character coefficients and cubic traces')
    total=0
    for p,q in [(1031,1033),(1031,1063),(1031,1069),(1031,5717)]:
        for kind in SIGNS:
            total+=conditional(p,q,kind)
    print(total,'short residues with conditional mean, mean square and variance checks')


if __name__=='__main__':
    check()
