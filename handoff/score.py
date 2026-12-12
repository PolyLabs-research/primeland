"""Paired CPU intervals, independent mixture checks and constant-finish estimates."""
from pathlib import Path
import argparse
import csv
import io
import json
import numpy as np
from cases import WIDTHS, CONTROL, SOURCES, layout, HERE

NBOOT = 40000


def samples(folder):
    with (folder/'blocks.csv').open() as f:
        blocks = list(csv.DictReader(f))
    clock = {}
    with (folder/'timing.csv').open() as f:
        for r in csv.DictReader(f):
            key = r['source'],int(r['bits']),int(r['block'])
            clock.setdefault(key,[]).append(r)
    data = {}
    cores = json.loads((folder/'run.json').read_text())['cores']
    for r in blocks:
        src,b,j = r['source'],int(r['bits']),int(r['block'])
        count,size = layout(b,src)
        assert size == int(r['size']) and int(r['core']) == cores[j%len(cores)]
        assert 0 <= int(r['prefix_hits']) <= int(r['hits']) <= size
        nr = 3 if src == 'ordinary' else 2
        times = np.zeros((nr,nr,2))
        slots = np.zeros((nr,nr),int)
        for t in clock.pop((src,b,j)):
            k = ('original','shift','direct').index(t['route'])
            rep,s = int(t['pass']),int(t['slot'])
            assert not times[rep,k,1]
            a,z = int(t['scan_ns']),int(t['total_ns'])
            assert z>a>=0 and (a==0)==(k==2)
            slots[rep,s] = k+1
            times[rep,k] = a,z
        assert all(sorted(row)==list(range(1,nr+1)) for row in [*slots,*slots.T])
        avg = times.mean(axis=0)
        group = data.setdefault((src,b),[])
        assert len(group) == j
        group.append([*avg[0],*avg[1],avg[-1,1] if nr==3 else 0,
                      size-int(r['hits']),int(r['prefix_hits']),int(r['visits'])])
    assert not clock
    assert len(data)==len(WIDTHS)+2*len(CONTROL)
    for (src,b),rows in data.items():
        count,size = layout(b,src)
        assert len(rows)==count
        yield src,b,np.array(rows)/size


def resample(a,seed):
    rng=np.random.default_rng(seed)
    k=len(a)
    boot=np.empty((NBOOT,a.shape[1]))
    for i in range(0,NBOOT,500):
        select=rng.integers(0,k,size=(500,k))
        freq=np.bincount((np.arange(500)[:,None]*k+select).ravel(),minlength=500*k)
        boot[i:i+500] = (freq.reshape(500,k)@a)/k
    return np.vstack((a.mean(axis=0),boot))


def interval(result,name,values,family=1):
    low,high=np.quantile(values[1:],[.025/family,1-.025/family])
    result.update({name:values[0],name+'_low':low,name+'_high':high})


def budget(x):
    # The same finish is required under both treatments. Average the two
    # observed finishes to separate mask costs from timing fluctuations.
    scan,total,fast,full=x[:,:4].T
    base=scan+((total-scan)+(full-fast))/2
    return base,scan-fast


def estimate(x):
    base,delta=budget(x)
    return 100*delta/base


def saving(x):
    return 100*(1-x[:,3]/x[:,1])


def summary(src,b,x):
    a,t,z,u,d,miss,early,visits=x.T
    count,size=layout(b,src)
    n=count*size
    row=dict(source=src,bits=b,products=n,misses=round(n*miss[0]),prefix_hits=round(n*early[0]),
             fallback_pct=100*miss[0],visits=visits[0],scan_ns=a[0],shift_scan_ns=z[0],
             total_ns=t[0],shift_total_ns=u[0],direct_ns=d[0] if src=='ordinary' else '')
    interval(row,'scan_saved_ns',a-z)
    interval(row,'scan_pct',100*(1-z/a))
    interval(row,'total_pct',saving(x),len(WIDTHS) if src=='ordinary' else 2*len(CONTROL))
    interval(row,'equal_finish_pct',estimate(x))
    interval(row,'direct_pct',100*(1-u/d) if src=='ordinary' else np.zeros(len(x)),len(WIDTHS))
    if src!='ordinary':
        for k in ('direct_pct','direct_pct_low','direct_pct_high'):
            row[k]=''
    return row


def mix(b,ordinary,close,held):
    fitted=(ordinary+7*close)/8
    r=dict(bits=b,predicted_fallback_pct=100*fitted[0,5],actual_fallback_pct=100*held[0,5])
    for name,fn in [('total',saving),('equal_finish',estimate)]:
        pred=fn(fitted)
        obs=fn(held)
        r['predicted_'+name]=pred[0]
        r['observed_'+name]=obs[0]
        interval(r,'error_'+name,obs-pred)
    for goal in (1,5):
        # For an ordinary share w, savings clear goal iff
        # (1-w)*excess_close + w*excess_ordinary >= 0.
        def excess(x):
            base,delta=budget(x)
            return delta-base*(goal/100)
        c,o=excess(close),excess(ordinary)
        assert c[0]>=0 or o[0]<0
        w=np.ones_like(c)
        np.divide(c,c-o,out=w,where=(o<0)&(c>0))
        w[(o<0)&(c<=0)]=0
        r[f'ordinary_limit_{goal}_pct']=100*w[0]
        interval(r,f'fallback_limit_{goal}_pct',100*w*ordinary[:,5])
    return r


def format_csv(rows):
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=list(rows[0]),lineterminator='\n')
    w.writeheader()
    for row in rows:
        w.writerow({k:f'{v:.7f}' if isinstance(v,float) else v for k,v in row.items()})
    return s.getvalue()


def score(folder,check):
    all_rows=[]
    control={}
    for src,b,a in samples(folder):
        x=resample(a,461201+10*b+SOURCES.index(src))
        r=summary(src,b,x)
        all_rows.append(r)
        if b in CONTROL:
            control[src,b]=x
        print(f"{src[:1]} {b:3} {r['total_pct']:6.3f} [{r['total_pct_low']:7.3f},{r['total_pct_high']:7.3f}]",
              f"vs direct [{r['direct_pct_low']:7.3f},{r['direct_pct_high']:7.3f}]" if src=='ordinary' else '')
    mixes=[mix(b,*(control[src,b] for src in SOURCES)) for b in CONTROL]
    for name,rows in [('summary.csv',all_rows),('mixtures.csv',mixes)]:
        content=format_csv(rows)
        if check:
            assert (folder/name).read_text()==content
        else:
            (folder/name).write_text(content)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path,nargs='?',default=HERE)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    score(args.folder,args.check)
