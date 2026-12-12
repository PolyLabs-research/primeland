"""Independent small checks for distributions, controls and follow-up frequencies."""
from collections import Counter
from itertools import combinations
from math import comb, gcd
from statistics import mean
import csv

from analyse import load,save
from cases import jobs
from follow import follow
from laws import condition,controls,hypergeom


def laws():
    for n in range(3,25):
        for a in range(2,n):
            for m in range(n+1):
                # Draw size m, with a marked objects among n.
                prob=[comb(a,j)*comb(n-a,m-j)/comb(n,m) for j in range(m+1)]
                lo,pmf=hypergeom(n,a,m)
                padded=[0.]*lo+pmf+[0.]*(m+1-lo-len(pmf))
                assert all(abs(x-y)<1e-13 for x,y in zip(padded,prob))
                for j in range(m+1):
                    assert abs(condition(n,a,j,True)(m)-sum(prob[j:]))<1e-13
                    assert abs(condition(n,a,j,False)(m)-sum(prob[:j+1]))<1e-13
    # Enumerate local shuffles at a fixed start, including windows longer than p.
    p,q,a,b=5,7,3,4
    for k in range(1,q+1):
        values=Counter()
        fixed=Counter()
        for u in combinations(range(p),a):
            for v in combinations(range(q),b):
                values[sum(i%p in u and i in v for i in range(k))]+=1
        local=Counter()
        for s in range(p):
            u={(x+s)%p for x in (0,1,3)}
            local[sum(i%p in u for i in range(k))]+=1
            for v in combinations(range(q),b):
                fixed[sum(i%p in u and i in v for i in range(k))]+=1
        for edge in range(k+1):
            for high in (0,1):
                refs=controls(p,q,a,b,k,local,edge,high)
                for table,ref in zip((values,fixed),refs):
                    good=sum(n for x,n in table.items() if (x>=edge if high else x<=edge))
                    assert abs(good/sum(table.values())-ref)<1e-13


def small(data):
    hist=load(data)
    for i,shape,e,p,q,kind,n,length,trials,seed,count,*widths in jobs():
        if e!=5:
            continue
        h=p*q
        alive=bytearray(h)
        for a in range(1,h):
            if gcd(a,h)==1:
                z=(a+n*pow(a,-1,h))*((h+1)//2)%h
                alive[z]=1
        assert sum(alive)==length
        from itertools import accumulate
        prefix=list(accumulate(alive+alive[:max(widths)],initial=0))
        for k in widths:
            assert Counter(y-x for x,y in zip(prefix[:h],prefix[k:]))==hist['E',i,k]
    print('Ordered-pair check passed on all grids in the smallest band')


def census(raw,audited,out):
    source,checks=load(raw),load(audited)
    with (out/'fresh.csv').open() as src:
        rows=list(csv.DictReader(src))
    rates=[]
    for i,shape,e,p,q,kind,n,length,trials,seed,count,k in follow():
        if e>10:
            continue
        assert source['Q',i,p]==checks.pop(('Q',i,p))
        full=checks.pop(('A',i,p))
        h=p*q
        assert sum(full.values())==h and sum(x*n for x,n in full.items())==length*p
        for r in rows:
            if int(r['id'])!=i:
                continue
            edge=int(r['edge'])
            hits=sum(f for x,f in full.items() if (x>=edge if r['tail']=='dense' else x<=edge))
            rates.append(dict(id=i,exponent=e,tail=r['tail'],starts=h,hits=hits,exact_rate=hits/h,
                              sampled=float(r['rate']),local_shuffle=float(r['local_shuffle']),
                              keep_q=float(r['keep_q'])))
    assert not checks and len(rates)==288
    save(out/'census.csv',rates)
    results=[]
    for e in (8,9,10,'all'):
        sub=[r for r in rates if e=='all' or r['exponent']==e]
        mae={k:mean(abs(r[k]-r['exact_rate']) for r in sub)
             for k in ('sampled','local_shuffle','keep_q')}
        results.append(dict(exponent=e,cases=len(sub),starts=sum(r['starts'] for r in sub)//2,
                            sample_mae=mae['sampled'],local_mae=mae['local_shuffle'],
                            keep_q_mae=mae['keep_q'],reduction=1-mae['keep_q']/mae['local_shuffle']))
    print('Independent census',results[-1])
    save(out/'census_summary.csv',results)
