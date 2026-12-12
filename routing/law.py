"""Post-trial diagnostics. Leading term of the continuous six-window model."""
from audit import stages
from forecast import *
from report import load,fmt
from math import log,sqrt
import numpy as np

Z=(1-log(2))/2


def constants(rule):
    # For the fixed schedule bands, integrate the leading interval lengths.
    # The density of x cancels the denominator in the conditional probability.
    ends,ids,plans=rule
    u2=ends[-1]+1
    low=.5
    sums=[0.0]*6
    for end,index in zip(ends,ids,strict=True):
        high=(end+1)/u2
        for k,l,r in stages(plans[index]):
            a,b=SPLITS[k]
            cap=min(high,b/a)
            if cap<=low:
                continue
            integral=4*(cap**.75-low**.75)/3
            sides=1 if a==b else 2
            sums[k]+=sides*4*(sqrt(r)-sqrt(l))*integral/(a*b)**.25/Z
        low=high
    assert low==1
    return sums


def fraction(n,h,p,order,amount):
    counts=n[order]
    remainder=amount-counts.cumsum()+counts
    weights=np.clip(remainder,0,counts)/np.maximum(counts,1)
    return weights@h[order],weights@(counts*p[order])


def compute(path):
    cfg,tables=read_tables()
    cells=load(path/'bins.csv')
    main=load(path/'comparisons.csv')
    for b,row in zip(WIDTHS,main,strict=True):
        flags,p=tables[b]
        p=np.array(p)
        mask=np.array(list(flags),dtype=bool)
        data=[r for r in cells if int(r['bits'])==b]
        assert [int(r['bin']) for r in data]==list(range(COUNT))
        n=np.array([int(r['products']) for r in data])
        h=np.array([int(r['hits']) for r in data])
        assert 0<=h.min() and (h<=n).all()
        assert n.sum()==int(row['products']) and h.sum()==int(row['hits'])
        assert n[mask].sum()==int(row['scanned']) and h[mask].sum()==int(row['kept'])
        assert abs(n@p-float(row['predicted']))<1e-5
        const=constants(cfg['prices'][str(b)]['schedule'])
        top=np.arange(COUNT)[::-1]
        rate_idx=np.argsort(-p,kind='stable')
        largest,expect=fraction(n,h,p,top,n[mask].sum())
        largest_10,_=fraction(n,h,p,top,n.sum()/10)
        forecast_10,_=fraction(n,h,p,rate_idx,n.sum()/10)
        scale=2**(b/4)
        out=dict(bits=b,constant=sum(const),predicted_hits_leading=n.sum()*sum(const)/scale,
                 observed_hits=h.sum(),observed_constant=scale*h.sum()/n.sum(),
                 largest_matched_hits=largest,largest_predicted=expect,
                 largest_decile=largest_10,forecast_decile=forecast_10)
        out.update({k:v for k,v in zip(('1to1','5to3','7to5','5to4','6to5','9to7'),const,strict=True)})
        yield out


if __name__=='__main__':
    rows=list(compute(HERE))
    target=HERE/'law.csv'
    if sys.argv[1:]==['--check']:
        assert target.read_text()==fmt(rows)
    else:
        assert len(sys.argv)==1
        target.write_text(fmt(rows))
