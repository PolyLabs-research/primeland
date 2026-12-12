"""Resolve first hits by ratio using exact integer arithmetic on the labels."""
from forecast import *
from report import fmt,load
from audit import stages
from math import isqrt
from multiprocessing import get_context
import argparse


def outcomes(bits):
    cfg,tables=read_tables()
    flags=tables[bits][0]
    ends,ids,plans=cfg['prices'][str(bits)]['schedule']
    paths=list(map(stages,plans))
    rows=[r for r in load(HERE/'increment.csv') if int(r['bits'])==bits]
    counts=[0]*6
    kept=[0]*6
    for row in rows:
        pairs=sample(bits,row['tag'],int(row['block']))
        raw=[]
        for p,q in pairs:
            n=p*q
            path=paths[ids[bisect_left(ends,n)]]
            pos=[None]*6
            for k,lo,hi in path:
                a,b=SPLITS[k]
                if pos[k] is None:
                    # Each true midpoint has the requested parity, so dropping
                    # the low bit of its distance to ceil(sqrt(MN)) is exact.
                    pos[k]=((a*p+b*q)//2-isqrt(a*b*n-1)-1)//2
                if lo<=pos[k]<hi:
                    raw.append(p if a*p<b*q else q)
                    counts[k]+=1
                    kept[k]+=flags[advice_index(n,bits)]
                    break
            else:
                raw.append(0)
        assert fingerprint(raw)==row['divisors']
    assert sum(counts)==sum(int(r['hits']) for r in rows)
    assert sum(kept)==sum(int(r['kept']) for r in rows)
    print(bits,counts,'retained',kept,flush=True)
    return counts,kept


def run(workers):
    rows=load(HERE/'law.csv')
    with get_context('fork').Pool(workers) as pool:
        result=pool.map(outcomes,WIDTHS)
    names=['1to1','5to3','7to5','5to4','6to5','9to7']
    for b,row,(counts,kept) in zip(WIDTHS,rows,result,strict=True):
        for k,name in enumerate(names):
            yield dict(bits=b,ratio=name,observed=counts[k],kept=kept[k],
                       leading_hits=float(row[name])*2*NTEST*BLOCK*2**(-b/4))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=7)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    path=HERE/'contributions.csv'
    data=fmt(list(run(args.workers)))
    if args.check:
        assert path.read_text()==data
    else:
        path.write_text(data)
