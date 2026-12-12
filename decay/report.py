"""Check the registered forecasts, score both arms and resample whole series."""
from collections import defaultdict
from random import Random
from statistics import median
import subprocess
from forecast import score,mean,line,predictions,integrity,audit,HERE,math
from design import RATIOS,SIGNS,read

BANDS=tuple(range(9,14))


def groups(data,key):
    out=defaultdict(list)
    for r in data:
        out[key(r)].append(r)
    return out


def load():
    integrity()
    subprocess.run(['sha256sum','--quiet','-c','forecast.sha256'],cwd=HERE,check=True)
    train=list(map(score,audit(HERE,'fit')))
    assert predictions(train)==(HERE/'forecasts.csv').read_text()
    return train+list(map(score,audit(HERE,'reserve')))


def rate(means):
    return line(BANDS,[math.log10(m) for m in means])[0]


def series(data,key):
    values=groups(data,lambda t:(key(t),t.e))
    return {k:[mean(t.err for t in values[k,e]) for e in BANDS]
            for k in sorted({key(t) for t in data})}


def resample(curves):
    rng=Random(712031)
    slopes=[]
    for _ in range(5000):
        draws=[curves[r,rng.randrange(16)] for r in RATIOS for j in range(16)]
        slopes.append(rate([mean(b) for b in zip(*draws)]))
    slopes.sort()
    return slopes[124],slopes[4874]


def within(data):
    cross=ss=0.
    for group in groups(data,lambda t:(t.r,t.k)).values():
        d=groups(group,lambda t:t.e)
        xs=[math.log10(d[e][0].h) for e in BANDS]
        ys=[math.log10(mean(t.err for t in d[e])) for e in BANDS]
        x0,y0=mean(xs),mean(ys)
        cross+=sum((x-x0)*(y-y0) for x,y in zip(xs,ys))
        ss+=sum((x-x0)**2 for x in xs)
    return cross/ss


def report(data):
    bands=groups(data,lambda t:t.e)
    means={e:mean(t.err for t in rows) for e,rows in bands.items()}
    for e,rows in bands.items():
        errs=sorted(t.err for t in rows)
        print(e,len(rows),'mean median p95 max both wins signed',
              *[round(x,8) for x in (means[e],median(errs),errs[math.ceil(.95*len(errs))-1],
              errs[-1],mean(t.both for t in rows),sum(t.win for t in rows),mean(t.signed for t in rows))])
    good=True
    for row in read(HERE/'forecasts.csv'):
        e=int(row['target'])
        err=[abs(float(row[q])/means[e]-1) for q in ('fitted','fourth_root','flat')]
        print(e,'fitted, fixed, flat misses (%)',*[round(v*100,5) for v in err])
        if e==13:
            nearer=err[0]<err[2]
        good &= err[1]<=.15
    balanced=[t for t in data if t.e in BANDS]
    b=rate([means[e] for e in BANDS])
    curves=series(balanced,lambda t:(t.r,t.k))
    lo,hi=resample(curves)
    print('slope',b,'95% sensitivity',lo,hi,'per decade',10**b,'within',within(balanced))
    for name,func in [('ratio',lambda t:t.r),('square',lambda t:t.sign),
                      ('ratio and square',lambda t:(t.r,t.sign)),('series',lambda t:(t.r,t.k))]:
        subset=series(balanced,func)
        slopes=list(map(rate,subset.values()))
        print(name,'improved',sum(m[-1]<m[0] for m in subset.values()),'of',len(subset),
              'strictly decreasing',sum(all(y<x for x,y in zip(m,m[1:])) for m in subset.values()),
              'slope range',min(slopes),max(slopes))
        if len(subset)==16:
            all_better=all(m[-1]<m[0] for m in subset.values())
        if len(subset)<=4:
            for key,m in subset.items():
                print(key,*[round(v,7) for v in m],round(rate(m),5))
    print('decline supported',hi<0 and all_better and nearer,'fourth-root checks',lo<=-.25<=hi,good)
    paired=groups(balanced,lambda t:(t.r,t.k,t.sign,t.draw))
    samples=[sorted(m,key=lambda t:t.e) for m in paired.values()]
    assert all(len(m)==5 for m in samples)
    worse=[sum(m[j].err>m[i].err for m in samples) for i,j in [(0,1),(1,2),(2,3),(3,4),(0,4)]]
    print('draws with larger errors out of',len(samples),'adjacent and endpoint',worse)
    print('total wins',sum(t.win for t in data),'of',len(data))


if __name__=='__main__':
    report(load())
