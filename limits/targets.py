"""Deterministic new inputs for the scale checks, plus reference cases."""
from sweep import grids,hashlib,math,read,HERE

NEW={'10T':(2500000,4000000),'100T':(8000000,12500000),'1P':(31000000,32258065)}


def prime(x):
    return x>=3 and x%2==1 and all(x%i for i in range(3,math.isqrt(x)+1,2))


def above(x):
    x+=1
    while not prime(x):
        x+=1
    return x


def make_case(p,q,n,idx=0):
    if not (3<=p<q<=2**25 and prime(p) and prime(q)):
        raise ValueError('Supply odd primes 3 <= p < q <= 33,554,432.')
    n%=p*q
    if math.gcd(n,p*q)!=1:
        raise ValueError('N must be coprime to both primes.')
    kind=''.join('S' if pow(n,(r-1)//2,r)==1 else 'N' for r in (p,q))
    return f'{idx} {len(str(p*q))-1} {p} {q} {kind} {n} 0 0'


def new_case(name):
    p,q=map(above,NEW[name])
    digest=hashlib.sha256(('primeland-limits-'+name).encode()).digest()
    n=int.from_bytes(digest,'big')%(p*q)
    while math.gcd(n,p*q)!=1:
        n+=1
    return make_case(p,q,n,100+list(NEW).index(name))


def params(case):
    _,_,p,q,kind,n,*_=case.split()
    p,q=int(p),int(q)
    a,b=((r+(1 if s=='S' else -1))//2 for r,s in zip((p,q),kind))
    return p,q,int(n),a,b


def totals(hist,case):
    p,q,n,a,b=params(case)
    items=[tuple(map(int,line.split())) for line in hist.splitlines()]
    assert all(0<=x<=p and f>0 for x,f in items)
    assert all(v[0]<w[0] for v,w in zip(items,items[1:]))
    assert sum(f for x,f in items)==p*q
    assert sum(x*f for x,f in items)==p*a*b
    odd,=[x for x,f in items if f%2]
    return sum(x*x*f for x,f in items),odd


def ten_hist(base):
    return ''.join(r['count']+' '+r['frequency']+'\n' for r in read(base/'ten-bins.csv'))
