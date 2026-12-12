"""A log-ratio estimate for the scheduled windows. No timing or test labels."""
from bisect import bisect_left
from math import asinh, log, sqrt, fsum
from pathlib import Path
from random import Random
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'handoff'))
from cases import draw, fingerprint

WIDTHS = (72,80,82,84,86,88,96)
COUNT = 8192
BLOCK = 1024
NTEST = 256
SEED = 'Primeland log-ratio forecast / 12 Dec 2026 / v1'
SPLITS = ((1,1),(5,3),(7,5),(10,8),(12,10),(9,7))


def sample(bits,tag,index,count=BLOCK):
    used=set()
    rng=Random(f'{SEED} {bits} {tag} {index}')
    return [draw(rng,bits,False,used) for _ in range(count)]


def advice_index(n,bits):
    return (n >> (bits-14))-COUNT


def chance(x,bits,plan):
    """Measure a union of log-ratio intervals using the unrounded endpoint."""
    pre,extra,bonus,tail=plan
    limit=-log(x)
    spans=[]
    for k,(a,b) in enumerate(SPLITS):
        length=pre[k]+extra[k]+(bonus if k==0 else tail if k==2 else 0)
        if not length:
            continue
        # The extended schedules always join the window's original end.
        if k==2:
            assert pre[k]==8192 or not extra[k]
            if not pre[k] and tail:
                # The tail can be scheduled alone. It begins at 8,192.
                # Only keep the annulus between the two radii.
                length+=8192
        lower=8192 if k==2 and not pre[k] and tail else 0
        scale=sqrt(a*b*x*(1<<bits))
        outer=4*asinh(sqrt(length/scale))
        inner=4*asinh(sqrt(lower/scale))
        centre=log(a/b)
        for left,right in [(centre-outer,centre-inner),(centre+inner,centre+outer)]:
            if left<limit and right>0:
                spans.append((max(left,0),min(right,limit)))
    covered=last=0.0
    for l,r in sorted(spans):
        covered+=max(0,r-max(l,last))
        last=max(last,r)
    return min(1.0,covered/limit)


def table(bits,settings):
    ends,ids,plans=settings['schedule']
    price=settings['direct_ns']-settings['check_ns']
    prob=[]
    flags=bytearray()
    weights=[]
    margin=[]
    for i in range(COUNT):
        n=(2*(COUNT+i)+1) << (bits-15)
        assert advice_index(n,bits)==i
        x=n/(1<<bits)
        j=ids[bisect_left(ends,n)]
        p=chance(x,bits,plans[j])
        prob.append(p)
        m=p*price-settings['scan_ns'][j]
        flags.append(int(m>0))
        margin.append(m)
        weights.append(-log(x))
    mass=fsum(weights)
    def mean(values):
        return fsum(v*w for v,w in zip(values,weights,strict=True))/mass
    return bytes(flags),prob,dict(hit=mean(prob),opened=mean(flags),
        all_ns=mean(margin),edge_ns=mean(max(m,0) for m in margin)-max(0,mean(margin)))


def read_tables():
    config=json.loads((HERE/'calibration.json').read_text())
    tables={}
    for b in WIDTHS:
        cfg=config['prices'][str(b)]
        flags,prob,report=table(b,cfg)
        assert flags==bytes.fromhex(cfg['advice']) and report==cfg['report']
        tables[b]=flags,prob
    assert config['focus']==max(WIDTHS,key=lambda b:config['prices'][str(b)]['report']['edge_ns'])
    return config,tables
