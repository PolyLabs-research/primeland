"""Compare all counters with explicit array sums on small grids."""
from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess
import csv
import io
import numpy as np
from pick import query,pick
from cases import ROOT

CASES=[query(2053,2063,1),query(2131,3067,53),query(2111,4099,101),query(2081,8209,17)]


def direct(case):
    _,_,p,q,_,n,low,high=case
    def mask(r):
        y=np.arange(r,dtype=np.int64)
        return np.isin((y*y-n)%r,y*y%r)
    a,b=mask(p),mask(q)
    totals=np.zeros(3,dtype=np.int64)
    splits={w:0 for w in (256,512,1024,2048)}
    y=np.arange(q+p)
    for t in range(p):
        cells=a[(t*q+y)%p]&b[y%q]
        prefix=np.r_[0,np.cumsum(cells)]
        x=prefix[p:]-prefix[:-p]
        delta=np.diff(x)
        totals[0]+=(x[:-1]<=low).sum()
        totals[1]+=(x[:-1]>=high).sum()
        for w in (64,256,512,1024,2048):
            first=np.arange(0,q,w)
            size=np.minimum(q-first,w)
            lower=x[first]-np.add.reduceat(delta<0,first)
            upper=x[first]+np.add.reduceat(delta>0,first)
            uncertain=(lower<=low)|(upper>=high)
            if w==64:
                totals[2]+=size[uncertain & (upper>low) & (lower<high)].sum()
            else:
                splits[w]+=size[uncertain].sum()
    return tuple(totals),splits


def check():
    with TemporaryDirectory() as work:
        path=Path(work)/'cases'
        path.write_text(''.join(' '.join(map(str,(i,*c[1:])))+'\n' for i,c in enumerate(CASES)))
        outputs=[]
        for method in ('test','follow'):
            output=subprocess.check_output(['bash','bench.sh',method,str(path)],cwd=ROOT,text=True)
            outputs.extend(csv.DictReader(io.StringIO(output)))
    selected=pick(CASES,True)
    for i,c in enumerate(CASES):
        (s,d,count),splits=direct(c)
        rows=[r for r in outputs if int(r['id'])==i]
        assert len(rows)==31
        for r in rows:
            assert int(r['sparse'])==s and int(r['dense'])==d
            if r['method']!='scan':
                assert int(r['individual'])==count
            if 'width' in r and r['method'] not in ('scan','prior'):
                assert int(r['split'])==splits[int(r['width'])]
        result=selected[i]
        assert tuple(map(int,result[5:]))==(s,d,splits[int(result[0])],count)
    print('Direct checks passed for all fixed and automatic methods on four small grids.')


if __name__=='__main__':
    check()
