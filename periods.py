"""Predicted bound from local counts; direct weights from independent square histograms."""
import csv,math,sys
from pathlib import Path
from functools import lru_cache
from collections import Counter
from itertools import product
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parent
SPECIAL=[15015,255255,3**10,5**7,7**6,11**5,13**4,17**4,105**2,315**2,3**3*5**2*7**2,3*5*7*11*13*19,3*5*7*11*13*23,3*5*7*11*13*29]
def factor(n):
    d=2
    while d*d<=n:
        if n%d==0:
            e=0
            while n%d==0:
                n//=d;e+=1
            yield d,e
        d+=1 if d==2 else 2
    if n>1:yield n,1

def local(p,e,square):
    if not square:return (p-1)//2,False
    length=2+(p-3)//2*p**(e-1)+sum((p-1)*p**(e-2*t-1) for t in range(1,(e+1)//2))
    return length,p!=3 or e>=3

def profiles(m):
    fs=list(factor(m))
    for signs in product((True,False),repeat=len(fs)):
        pieces=[local(p,e,a) for (p,e),a in zip(fs,signs)]
        yield signs,math.prod(k for k,_ in pieces) if any(active for _,active in pieces) else 1
def bound(m):
    return math.lcm(*(v for _,v in profiles(m)))

def min_base(u,k):
    return math.prod(p**((a+k-1)//k) for p,a in factor(u)) if u>1 else 2
def digits(u,b):
    if u==1:return 0
    fs=dict(factor(b))
    if any(p not in fs for p,a in factor(u)):return None
    return max((a+fs[p]-1)//fs[p] for p,a in factor(u))

@lru_cache(maxsize=2)
def tables(m):
    roots=[0]*m
    sq=[i*i%m for i in range(m)]
    for i in sq:roots[i]+=1
    return sq,roots
def word(m,n):
    sq,roots=tables(m)
    return bytes(filter(None,(roots[i-n] for i in sq))) if max(roots)<256 else tuple(v for i in sq if (v:=roots[i-n]))
def primitive(seq):
    if isinstance(seq,bytes):return (seq+seq).find(seq,1)
    k=len(seq)
    for p,e in factor(k):
        for _ in range(e):
            d=k//p
            if seq[d:]!=seq[:-d]:break
            k=d
    return k
def signatures(m,n):
    return tuple(pow(n,(p-1)//2,p)==1 for p,e in factor(m))
def witness(m,signs,j):
    n=0
    for (p,e),yes in zip(factor(m),signs):
        h=p**e
        r=1 if yes else next(a for a in range(2,p) if pow(a,(p-1)//2,p)!=1)
        a=r*(1+j%(p-1))**2%h
        n+=a*(m//h)*pow(m//h,-1,h)
    return n%m
def run(m):
    target=bound(m)
    found=1
    seen=set()
    certificates=[]
    less=0
    maxperiod=1
    if m<=501:
        cand=(n for n in range(1,m) if math.gcd(n,m)==1)
    else:
        poss=sorted(profiles(m),key=lambda item:-item[1])
        cand=(witness(m,s,j) for j in range(6) for s,v in poss if found%v!=0)
    for n in cand:
        if n in seen:continue
        seen.add(n)
        signs=signatures(m,n)
        ps=[local(p,e,s) for (p,e),s in zip(factor(m),signs)]
        eff=math.prod(k for k,a in ps)
        bound_here=eff if any(a for k,a in ps) else 1
        w=word(m,n)
        mult=math.prod(p**(e-1) for (p,e),s in zip(factor(m),signs) if not s)
        assert len(w)==eff*mult,(m,n,len(w),eff,mult)
        d=primitive(w)
        assert bound_here%d==0
        if d<bound_here:less+=1
        maxperiod=max(maxperiod,d)
        if found%d!=0:
            found=math.lcm(found,d)
            certificates.append(dict(modulus=m,residue=n,period=d,survivors=len(w),running_lcm=found))
        if m>501 and found==target:break
    status='exact' if found==target else 'smaller' if m<=501 else 'open'
    result=dict(modulus=m,upper=target,lower=found,status=status,unit_count=len(seen),
                exhaustive=int(m<=501),shortened=less,largest_seen=maxperiod,
                base2digits=min_base(target,2),min_base=max(2,math.prod(p for p,_ in factor(target))),
                digits_at_min=digits(target,max(2,math.prod(p for p,_ in factor(target)))),digits_in_12=digits(target,12))
    return result,certificates
def save(name,rows):
    with (ROOT/name).open('w') as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)
def main():
    tests=sorted(set(range(3,10002,2))|set(SPECIAL))
    with ProcessPoolExecutor(8) as pool:
        res=list(pool.map(run,tests,chunksize=12))
    rows=[r for r,c in res]
    save('bounds.csv',rows)
    save('witnesses.csv',[a for r,c in res for a in c])
    print(Counter(r['status'] for r in rows))
    print([r['modulus'] for r in rows if r['status']!='exact'][:50])
    print(sum(r['unit_count'] for r in rows if r['exhaustive']))
if __name__=='__main__':main()
