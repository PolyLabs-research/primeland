"""Paired incremental and complete CPU comparisons. Positive favours the table."""
from forecast import *
import csv
import io
import argparse
import numpy as np

DRAWS=40000


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def fmt(rows):
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=rows[0].keys(),lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({k:f'{x:.6f}' if isinstance(x,float) else x for k,x in r.items()})
    return s.getvalue()


def bounds(r,k,observed,boot,family=1):
    low,high=np.quantile(boot,[.025/family,1-.025/family])
    r.update({k:observed,k+'_low':low,k+'_high':high})


def bootmeans(x,seed):
    # Shape is (cohort, paired blocks, measures).
    nc,n,p=x.shape
    rng=np.random.default_rng(seed)
    out=np.empty((DRAWS,p))
    for j in range(0,DRAWS,500):
        idx=rng.integers(n,size=(500,nc,n))
        idx+=n*np.arange(nc*500).reshape(500,nc,1)
        counts=np.bincount(idx.ravel(),minlength=n*nc*500)
        out[j:j+500]=(counts.reshape(500,nc*n)@x.reshape(nc*n,p))/(n*nc)
    return out


def increment(b,rows,cfg):
    a=[]; scans=hits=kept=0
    for tag in ('A','B'):
        group=[]
        current=[r for r in rows if r['tag']==tag]
        assert [int(r['block']) for r in current]==list(range(NTEST))
        for r in current:
            s,h,k,t,u,d,v,e,w=[int(r[key]) for key in ('opened','hits','kept','scan_ns','chosen_ns',
                                      'kept_direct_ns','kept_check_ns','lost_direct_ns','lost_check_ns')]
            assert 0<=k<=h<=BLOCK and k<=s<=BLOCK and h-k<=BLOCK-s
            assert t>0 and u>0 and (d>0)==(v>0)==(k>0) and (e>0)==(w>0)==(h>k)
            # D and V are direct and check prices of kept hits, E and W of missed hits.
            # Common FLINT work on scanner misses cancels from both comparisons.
            group.append([d-v-u,t-u-e+w,d-v+e-w-t,h-float(r['expected']),k-float(r['expected_kept'])])
            scans+=s
            hits+=h
            kept+=k
        a.append(group)
    x=np.array(a,dtype=float)
    x[:,:,:3]/=BLOCK
    diff=x.mean(axis=(0,1))
    assert abs(diff[0]-diff[1]-diff[2])<1e-6
    draws=bootmeans(x,b+903000)
    total=len(rows)*BLOCK
    r=dict(bits=b,products=total,scanned=scans,scanned_pct=100*scans/total,
           predicted=fsum(float(t['expected']) for t in rows),hits=hits,
           predicted_kept=fsum(float(t['expected_kept']) for t in rows),kept=kept,
           kept_pct=100*kept/hits,lift=(kept*total)/(hits*scans))
    for name in ('scan_ns','chosen_ns','kept_direct_ns','kept_check_ns','lost_direct_ns','lost_check_ns'):
        r[name]=sum(int(t[name]) for t in rows)/total
    for i,key in enumerate(('vs_direct_ns','vs_all_ns')):
        bounds(r,key,diff[i],draws[:,i],2*len(WIDTHS))
        for j,tag in enumerate('AB'):
            r[key+'_'+tag]=x[j,:,i].mean()
    r['all_vs_direct_ns']=diff[2]
    r['passes']=int(all(r[key+'_'+suffix]>0 for key in ('vs_direct_ns','vs_all_ns')
                        for suffix in ('low','A','B')))
    cost=sum(cfg[name] for name in ('generation_ns','calibration_ns','table_ns'))
    r['setup_ns']=cost
    r['amortise_products']=int(np.ceil(cost/min(diff[:2]))) if r['passes'] else ''
    print(b,'vs direct %.1f [%.1f, %.1f], vs all %.1f [%.1f, %.1f], passes %s'%(
          diff[0],r['vs_direct_ns_low'],r['vs_direct_ns_high'],diff[1],
          r['vs_all_ns_low'],r['vs_all_ns_high'],r['passes']))
    return r


def complete(b,rows):
    a=np.zeros((8,3,3))
    slot=np.zeros_like(a)
    scans=np.zeros_like(a)
    for r in rows:
        assert b==int(r['bits'])
        j,k,t,s=int(r['block']),('direct','all','chosen').index(r['route']),int(r['pass']),int(r['slot'])
        assert a[j,t,k]==0
        a[j,t,k]=int(r['total_ns'])/BLOCK
        scans[j,t,k]=int(r['scan_ns'])/BLOCK
        slot[j,t,k]=s+1
    assert np.all(a>scans) and np.all(a>0)
    assert np.all(np.sort(slot,axis=1)==np.arange(1,4)[None,:,None])
    assert np.all(np.sort(slot,axis=2)==np.arange(1,4))
    avg=a.mean(axis=(0,1))
    draws=bootmeans(a.mean(axis=1)[None],412780)
    r=dict(bits=b,products=8192)
    for name in ('opened','hits','kept'):
        r[name]=sum(int(x[name]) for x in rows)//9
    for k,key in enumerate(('direct','all','chosen')):
        r[key+'_ns']=avg[k]
        r[key+'_scan_ns']=scans[:,:,k].mean()
        if k!=2:
            bounds(r,'vs_'+key+'_ns',avg[k]-avg[2],draws[:,k]-draws[:,2])
            bounds(r,'vs_'+key+'_pct',100*(1-avg[2]/avg[k]),100*(1-draws[:,2]/draws[:,k]))
    print('live',r)
    return r


def summarise(path,check):
    cfg,tables=read_tables()
    main=load(path/'increment.csv')
    assert len(main)==2*NTEST*len(WIDTHS)
    out=[increment(b,[r for r in main if int(r['bits'])==b],cfg['prices'][str(b)]) for b in WIDTHS]
    live=[complete(cfg['focus'],load(path/'live.csv'))]
    for name,data in [('comparisons.csv',out),('complete.csv',live)]:
        file=path/name
        if check:
            assert file.read_text()==fmt(data)
        else:
            file.write_text(fmt(data))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('path',type=Path,nargs='?',default=HERE)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    summarise(args.path,args.check)
