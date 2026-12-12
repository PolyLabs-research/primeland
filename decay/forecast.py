"""Fit only bands 9 through 12, save forecasts for the two reserved scales."""
from dataclasses import dataclass
import math
from statistics import fmean as mean
from collect import HERE,integrity,audit,stats


@dataclass(frozen=True)
class Trial:
    e:int
    r:int
    k:int
    sign:str
    draw:int
    h:int
    err:float
    signed:float
    both:float
    win:bool


def score(row):
    _,var,both,short=stats(row)
    bias=100*(short/var-1)
    other=100*abs(both/var-1)
    return Trial(int(row['band']),int(row['ratio']),int(row['block']),row['class'],
                 int(row['draw']),int(row['p'])*int(row['q']),float(abs(bias)),
                 float(bias),float(other),abs(bias)<other)


def line(x,y):
    xbar=mean(x)
    ybar=mean(y)
    b=math.fsum((a-xbar)*(v-ybar) for a,v in zip(x,y,strict=True))/math.fsum((a-xbar)**2 for a in x)
    return b,ybar-b*xbar


def fit(data,target):
    assert target in (13,14)
    bands=[9,10,11,12]
    assert all(t.e in bands for t in data)
    sample=[t for t in data if target==13 or (t.k in (0,6,9,15) and t.draw<8)]
    m=[mean(t.err for t in sample if t.e==e) for e in bands]
    assert len(sample)==4*(4096 if target==13 else 512)
    lg=list(map(math.log10,m))
    b,a=line(bands,lg)
    est=10**(a+b*target)
    quarter=10**(mean(lg)-0.25*(target-mean(bands)))
    return [target,len(sample)//4,*m,b,est,quarter,m[-1]]


def predictions(data):
    header='target,per_band,mean9,mean10,mean11,mean12,slope,fitted,fourth_root,flat\n'
    for e in (13,14):
        vals=fit(data,e)
        header+=','.join(format(v,'.12g') for v in vals)+'\n'
    return header


if __name__=='__main__':
    integrity()
    data=list(map(score,audit(HERE,'fit')))
    output=predictions(data)
    print(output,end='')
    assert output==(HERE/'forecasts.csv').read_text()
