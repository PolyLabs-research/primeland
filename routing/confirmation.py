"""Audit the complete follow-up and estimate its paired intervals."""
from report import load,fmt,bounds,bootmeans
from audit import stages,divisor
from repeat import B,PER_CORE,WORKERS,sequence
from forecast import *
import numpy as np
import argparse


def verify(rows):
    cfg,tables=read_tables()
    ends,ids,plans=cfg['prices'][str(B)]['schedule']
    seqs=list(map(stages,plans))
    flags=tables[B][0]
    seen=set()
    for tag,n in [('cal',1),('A',NTEST),('B',NTEST),('live',8)]:
        for j in range(n):
            pairs=sample(B,tag,j,4096 if tag=='cal' else BLOCK)
            seen.update(p*q for p,q in pairs)
    assert len(seen)==4096+(2*NTEST+8)*BLOCK
    for i,r in enumerate(rows):
        pairs=sample(B,'repeat',i)
        ns=[p*q for p,q in pairs]
        assert not seen.intersection(ns) and len(set(ns))==len(ns)
        seen.update(ns)
        raw=[divisor(p,q,seqs[ids[bisect_left(ends,n)]]) for (p,q),n in zip(pairs,ns,strict=True)]
        idx=[j for j,n in enumerate(ns) if flags[advice_index(n,B)]]
        for k,values in [('products',ns),('labels',pairs),('divisors',raw),('choices',idx)]:
            assert fingerprint(values)==r[k]
        assert (len(idx),sum(map(bool,raw)),sum(bool(raw[j]) for j in idx))==tuple(
            int(r[k]) for k in ('opened','hits','kept'))
    print(len(rows)*BLOCK,'distinct new products all checked')


def score(rows):
    x=[]
    assert len(rows)==PER_CORE*WORKERS
    for i,r in enumerate(rows):
        assert (int(r['core']),int(r['index']))==(3+i//PER_CORE,i)
        assert list(map(int,r['order']))==sequence(i//PER_CORE,i%PER_CORE)
        d0,d1,a,t,u,v,k,l,m,n=[int(r[f]) for f in ('direct0','direct1','always','rule',
            'always_scan','rule_scan','keep_direct','keep_verify','drop_direct','drop_verify')]
        assert min(d0,d1)>0 and a>u>0 and t>v>0 and k>=l>=0 and m>=n>=0
        d=(d0+d1)/2
        x.append([d,a,t,d-t,a-t,d0-d1,k-l-v,u-v-m+n])
    arr=np.array(x).reshape(WORKERS,PER_CORE//4,4,-1).mean(axis=2)/BLOCK
    mu=arr.mean(axis=(0,1))
    boot=bootmeans(arr,361928)
    out=dict(bits=B,products=len(rows)*BLOCK)
    for k in ('opened','hits','kept'):
        out[k]=sum(int(r[k]) for r in rows)
    for j,name in enumerate(('direct_ns','all_ns','chosen_ns')):
        out[name]=mu[j]
    for i,k in enumerate(('vs_direct','vs_all','direct_twin','increment_direct','increment_all')):
        bounds(out,k+'_ns',mu[i+3],boot[:,i+3],3 if i<3 else 1)
        if i<3:
            j=1 if i==1 else 0
            bounds(out,k+'_pct',100*mu[i+3]/mu[j],100*boot[:,i+3]/boot[:,j],3)
        print(k,'%.1f [%.1f, %.1f] ns'%(out[k+'_ns'],out[k+'_ns_low'],out[k+'_ns_high']))
    print('scanned',out['opened'],'hits',out['hits'],'retained',out['kept'])
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('folder',type=Path,nargs='?',default=HERE)
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    rows=load(args.folder/'repeat.csv')
    text=fmt([score(rows)])
    file=args.folder/'confirmation.csv'
    if args.check:
        assert text==file.read_text()
    else:
        file.write_text(text)
    if args.verify:
        verify(rows)
