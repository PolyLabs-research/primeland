"""Reconstruct the decisions, divisor labels and forecast errors independently."""
from forecast import *
from verify import BASE, K, solutions
from functools import lru_cache
from multiprocessing import get_context
from math import isclose, log1p, exp
import argparse
import csv
import io
import subprocess


def stages(plan):
    pre,extra,bonus,tail=plan
    visits=[(k,0,pre[k]) for k in range(3)]
    visits.extend((k,BASE[k],extra[k]) for k in range(6))
    visits.extend([(0,BASE[0]+extra[0],bonus),(2,BASE[2],tail)])
    return [(k,start,start+h) for k,start,h in visits if h]


@lru_cache(None)
def possible(k):
    m=K[k] if K[k]%2 else 4*K[k]
    return [(a,m//a) for a in range(1,m+1) if m%a==0 and a>=m//a
            and a<=2*(m//a) and (m%2 or (a+m//a)%4==2 and a%2==0)]


def continuous(n,bits,plan):
    # Compute the allowed log-ratio length using the endpoints of each
    # scheduled stage, including any gaps. Enumerate the multiplier splits.
    limit=log((1<<bits)/n)
    cuts=[]
    for k,i,j in stages(plan):
        for a,b in possible(k):
            root=sqrt(a*b*n)
            def width(h):
                return 2*log1p((2*h+2*sqrt(h*(root+h)))/root)
            lo,hi=width(i),width(j)
            c=log(a/b)
            for left,right in ((c-hi,c-lo),(c+lo,c+hi)):
                if right>0 and left<limit:
                    cuts.extend([(max(0,left),1),(min(right,limit),-1)])
    length=previous=active=0
    for loc,d in sorted(cuts):
        if active:
            length+=loc-previous
        previous=loc
        active+=d
    assert active==0
    return length/limit


def validate_lookup(bits,cfg,flags,ps):
    ends,ids,plans=cfg['schedule']
    for i in range(COUNT):
        n=((1<<bits)//2)+(2*i+1)*(1<<(bits-15))
        j=ids[next(k for k,e in enumerate(ends) if e>=n)]
        p=continuous(n,bits,plans[j])
        assert isclose(p,ps[i],rel_tol=1e-9,abs_tol=2e-12),(bits,i,p,ps[i])
        assert flags[i]==int(p*(cfg['direct_ns']-cfg['check_ns'])>cfg['scan_ns'][j])


def divisor(p,q,seq):
    found={}
    for k,l,r in seq:
        if k not in found:
            found[k]=list(solutions(p,q,k))
        result=min(((j,d) for j,d in found[k] if l<=j<r),default=None)
        if result is not None:
            return result[1]
    return 0


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def audit_width(bits):
    cfg=config['prices'][str(bits)]
    ends,ids,plans=cfg['schedule']
    seqs=list(map(stages,plans))
    flags,ps=tables[bits]
    validate_lookup(bits,cfg,flags,ps)
    def products(pairs):
        ns=[p*q for p,q in pairs]
        assert all(p<q and p.bit_length()==q.bit_length()==bits//2 and n.bit_length()==bits
                   for (p,q),n in zip(pairs,ns,strict=True))
        assert not seen.intersection(ns) and len(set(ns))==len(ns)
        seen.update(ns)
        return ns
    seen=set()
    train=products(sample(bits,'cal',0,4096))
    assert fingerprint(train)==cfg['products']
    counts=[0]*len(plans)
    for n in train:
        counts[ids[bisect_left(ends,n)]]+=1
    assert counts==cfg['counts']
    lookup={(r['tag'],int(r['block'])):r for r in main if int(r['bits'])==bits}
    assert len(lookup)==2*NTEST
    if bits==config['focus']:
        for row in live:
            assert int(row['bits'])==bits
            first=lookup.setdefault(('live',int(row['block'])),row)
            for field in ('products','labels','choices','divisors','opened','hits','kept'):
                assert row[field]==first[field]
        assert len(lookup)==2*NTEST+8
    bins=[[0,0] for _ in range(COUNT)]
    for (tag,j),r in lookup.items():
        pairs=sample(bits,tag,j)
        ns=products(pairs)
        assert r['labels']==fingerprint(pairs) and r['products']==fingerprint(ns)
        cells=[n//(1<<(bits-14)) % COUNT for n in ns]
        picks=[i for i,x in enumerate(cells) if flags[x]]
        assert len(picks)==int(r['opened']) and r['choices']==fingerprint(picks)
        raw=[divisor(p,q,seqs[ids[bisect_left(ends,n)]]) for n,(p,q) in zip(ns,pairs,strict=True)]
        assert fingerprint(raw)==r['divisors']
        assert int(r['hits'])==sum(map(bool,raw))
        assert int(r['kept'])==sum(bool(raw[i]) for i in picks)
        if tag!='live':
            assert float(r['expected'])==fsum(ps[x] for x in cells)
            assert float(r['expected_kept'])==fsum(ps[cells[i]] for i in picks)
            for x,d in zip(cells,raw,strict=True):
                bins[x][0]+=1
                bins[x][1]+=int(bool(d))
    print(bits,len(seen),'distinct products including calibration, all checks passed',flush=True)
    return [[bits,i,v,w] for i,(v,w) in enumerate(bins)]


def run(path,workers,check):
    global config,tables,main,live
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','design.sha256','locked.sha256'],cwd=HERE,check=True)
    config,tables=read_tables()
    main=read(path/'increment.csv')
    live=read(path/'live.csv')
    assert len(main)==2*NTEST*len(WIDTHS) and len(live)==72
    with get_context('fork').Pool(workers) as pool:
        batches=pool.map(audit_width,WIDTHS)
    s=io.StringIO()
    w=csv.writer(s,lineterminator='\n')
    w.writerow(['bits','bin','products','hits'])
    for rows in batches:
        w.writerows(rows)
    target=path/'bins.csv'
    if check:
        assert target.read_text()==s.getvalue()
    else:
        target.write_text(s.getvalue())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('path',type=Path,nargs='?',default=HERE)
    parser.add_argument('--workers',type=int,default=7)
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    run(args.path,args.workers,args.check)
