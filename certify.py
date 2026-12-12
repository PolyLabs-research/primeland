"""Audit lower certificates using invertible ordered pairs and KMP period detection.
Compute an independent local upper bound by direct prime-power counting."""
import math,csv,json
from collections import defaultdict,Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
HERE=Path(__file__).resolve().parent

def split(n):
    # Only odd moduli in this run
    p=3
    while p*p<=n:
        if n%p==0:
            h=1
            while n%p==0:n//=p;h*=p
            yield p,h
        p+=2
    if n>1:yield n,n

def least(seq):
    fail=[0]*len(seq)
    for i in range(1,len(seq)):
        k=fail[i-1]
        while k and seq[i]!=seq[k]:k=fail[k-1]
        if seq[i]==seq[k]:k+=1
        fail[i]=k
    d=len(seq)-fail[-1]
    return d if len(seq)%d==0 else len(seq)

def local_bound(m):
    # Empirical local count at N=1 and nonsquare folded to the prime.
    A=[];B=[];flat=1
    for p,h in split(m):
        if h in (3,9):
            flat=2
            continue
        a=len({(x+pow(x,-1,h))%h for x in range(1,h) if x%p})
        b=(p-1)//2
        assert math.gcd(a,b)==1
        A.append(a);B.append(b)
    if not A:return 1
    return flat*math.prod(A)*math.prod(B)//math.gcd(*B)
def audit(job):
    m,target,units,cert=job
    half=(m+1)//2
    inverses=[(x,pow(x,-1,m)) for x in range(1,m) if math.gcd(x,m)==1]
    lower=1
    scanned=0
    all_period=1
    check_all=m<=501
    if check_all:assert len(inverses)==units
    for n in ([a for a,_ in inverses] if check_all else cert):
        assert math.gcd(n,m)==1
        mass=[0]*m
        for a,ainv in inverses:mass[((a+n*ainv)*half)%m]+=1
        word=[v for v in mass if v]
        d=least(word)
        all_period=math.lcm(d,all_period)
        if n in cert:
            claimed,size,partial=cert[n]
            assert (d,len(word))==(claimed,size)
            lower=math.lcm(lower,d)
            assert lower==partial
        scanned+=1
    assert lower==target==all_period==local_bound(m),(m,lower,target,all_period,local_bound(m))
    return scanned,len(inverses)*scanned

def main():
    cert=defaultdict(dict)
    with (HERE/'witnesses.csv').open() as f:
        for row in csv.DictReader(f):
            m,n,r,s,k=map(int,row.values())
            cert[m][n]=(r,s,k)
    with (HERE/'bounds.csv').open() as f:rows=list(csv.DictReader(f))
    jobs=[];radix_checks=0
    for row in rows:
        m=int(row['modulus']);u=int(row['upper'])
        b=int(row['base2digits'])
        assert b*b%u==0
        for p,_ in split(b//(b&-b)):
            assert (b//p)**2%u
        if b%2==0 and u>1:assert (b//2)**2%u
        b=int(row['min_base']);k=int(row['digits_at_min'])
        assert b**k%u==0 and (k==0 or b**(k-1)%u!=0)
        if u>1:
            assert all((b//p)**k%u for p,_ in split(b//(b&-b)))
            if b%2==0:assert (b//2)**k%u
        radix_checks+=1
        jobs.append((m,u,int(row['unit_count']),cert[m]))
    with ProcessPoolExecutor(10) as pool:totals=list(pool.map(audit,jobs,chunksize=12))
    report=dict(moduli=len(rows),certificates=sum(map(len,cert.values())),
                independent_words=sum(t[0] for t in totals),ordered_pairs=sum(t[1] for t in totals),
                radix_checks=radix_checks,exhaustive_moduli=sum(j[0]<=501 for j in jobs))
    (HERE/'audit.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)
if __name__=='__main__':main()
