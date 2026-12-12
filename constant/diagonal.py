"""Direct local checks. No transforms and no inputs from the measured panel."""
from math import isqrt
from functools import cache


def prime(n):
    return n>=3 and n%2==1 and all(n%i for i in range(3,isqrt(n)+1,2))


@cache
def chars(r):
    squares={x*x%r for x in range(r)}
    return [0]+[1 if x in squares else -1 for x in range(1,r)]


def kernel(r):
    # Every n appears once as the chosen representative divided by d squared.
    h=chars(r)
    f=[None]*r
    for n in [1,h.index(-1)]:
        m=sum(int(h[(x*x-n)%r]>=0)<<x for x in range(r))
        c4=r-1+2*h[n]
        assert m.bit_count()==(r+h[n])//2
        for d in range(1,(r+1)//2):
            z=4*n*pow(d,-2,r)%r
            assert f[z] is None
            f[z]=4*(m&((m<<d)|(m>>(r-d)))).bit_count()-c4
    assert sum(f[1:])==sum(h[i]*f[i] for i in range(1,r))==0
    return f


def form(r):
    reps=[]
    for b in range(1,isqrt(r//2)+1):
        a=isqrt(r-2*b*b)
        if a*a+2*b*b==r:
            reps.append((a,b))
    assert len(reps)==int(r%8 in (1,3))
    return reps[0] if reps else (0,0)


def prediction(r):
    a,b=form(r)
    unit=1 if r%4==1 else -1
    return (r+1)**2-10*(1+unit)+(8*(a*a-2*b*b+unit) if a else 0)


def check(n):
    counts={1:0,3:0,5:0,7:0}
    for r in range(3,n+1,2):
        if not prime(r):
            continue
        f=kernel(r)
        actual=sum(t*t for t in f[1:])
        assert actual==prediction(r),(r,actual,prediction(r))
        counts[r%8]+=1
        chars.cache_clear()
    print('Local diagonal',sum(counts.values()),'odd primes through',n,counts)


if __name__=='__main__':
    check(10000)
