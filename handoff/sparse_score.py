"""Evaluate the predictions from the ordinary and close means without refitting."""
from sparse import DESIGN, GROUPS, LEVELS, HERE
from score import saving, estimate, interval, format_csv, resample
from pathlib import Path
import argparse
import numpy as np
import csv
import json


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def inputs(b,folder):
    n,size=DESIGN[b]
    a=np.zeros((GROUPS,len(LEVELS),2,2,2))
    seen=np.zeros((GROUPS,len(LEVELS),2,2),int)
    miss=np.zeros((GROUPS,len(LEVELS)),int)
    groups=set()
    cores=json.loads((HERE/'run.json').read_text())['cores']
    for r in read(folder/'sparse-blocks.csv'):
        if int(r['bits'])!=b:
            continue
        j=int(r['block'])
        assert j not in groups and int(r['core'])==cores[j%len(cores)]
        groups.add(j)
        flags=r['miss_flags']
        assert len(flags)==max(LEVELS) and set(flags)<=set('01')
        miss[j]=[flags[:k].count('1') for k in LEVELS]
    assert len(groups)==GROUPS
    for r in read(folder/'sparse-times.csv'):
        if int(r['bits'])!=b:
            continue
        j,k,rep,slot=[int(r[x]) for x in ('block','ordinary','pass','slot')]
        mode=('original','shift').index(r['route'])
        index=(j,LEVELS.index(k),rep,mode)
        assert not seen[index]
        seen[index]=slot+1
        a[index]=[int(r['scan_ns']),int(r['total_ns'])]
    assert np.all(seen.sum(axis=2)==3) and np.all(seen.sum(axis=3)==3)
    assert np.all(a[...,0]>0) and np.all(a[...,1]>a[...,0])
    # Preserve correlations between conditions by resampling the whole outer block.
    return a.mean(axis=2).reshape(GROUPS,len(LEVELS)*4)/n,miss


def report(folder):
    baseline={(r['source'],int(r['bits'])):np.array(
        [float(r[k]) for k in ('scan_ns','total_ns','shift_scan_ns','shift_total_ns','fallback_pct')])
        for r in read(HERE/'summary.csv')}
    for b,(n,size) in DESIGN.items():
        a,miss=inputs(b,folder)
        draws=resample(a,b+15290).reshape(-1,len(LEVELS),4)
        for i,k in enumerate(LEVELS):
            x=draws[:,i,:]
            pred=(k*baseline['ordinary',b]+(n-k)*baseline['close',b])/n
            r=dict(bits=b,block_size=n,ordinary=k,blocks=GROUPS,misses=miss[:,i].sum(),
                   predicted_miss_pct=pred[4],actual_miss_pct=100*miss[:,i].mean()/n,
                   total_ns=x[0,1],shift_total_ns=x[0,3],predicted_pct=estimate(pred[None])[0])
            interval(r,'total_pct',saving(x),len(DESIGN)*len(LEVELS))
            interval(r,'equal_finish_pct',estimate(x))
            print('%d | %d/%d | %d misses | predicted %.3f | direct %.3f [%.3f,%.3f] | held %.3f'%(
                b,k,n,r['misses'],r['predicted_pct'],r['total_pct'],r['total_pct_low'],
                r['total_pct_high'],r['equal_finish_pct']))
            yield r


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path,nargs='?',default=HERE)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    s=format_csv(list(report(args.folder)))
    target=args.folder/'sparse-results.csv'
    if args.check:
        assert target.read_text()==s
    else:
        target.write_text(s)
