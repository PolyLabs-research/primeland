"""Larger test with bounded worker histograms and two new comparisons."""
import csv
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from statistics import median
from measure import ROOT,compile_engine,measure,audit,execute,FIELDS

EXTRA=ROOT.parent/'stretches'
METHODS=['prior','256','narrow']


def extra(exe,path):
    ref={r['id']:r for r in csv.DictReader((EXTRA/'repeat-grids.csv').read_text().splitlines())}
    cases=[s for s in (EXTRA/'repeat.txt').read_text().splitlines() if s.split()[0] in ('20','25')]
    assert len(cases)==2
    if exe:
        with (path/'extra.csv').open('x') as out,(path/'bins.csv').open('x') as freq:
            log=csv.writer(out,lineterminator='\n')
            log.writerow(FIELDS)
            freq.write('id,count,frequency\n')
            for line in cases:
                i=line.split()[0]
                saved=None
                for rep in range(4):
                    order=['prior','narrow'] if rep%2==0 else ['narrow','prior']
                    for slot,m in enumerate(order):
                        t,peak,h=execute(exe,m,line)
                        if saved is None:
                            saved=h
                            for entry in h.splitlines():
                                freq.write(i+','+entry.replace(' ',',')+'\n')
                        if saved!=h:
                            raise ValueError('New histogram mismatch')
                        log.writerow([i,12,rep,slot,m,t,peak,hashlib.sha256(h.encode()).hexdigest()])
                        out.flush()
    trials=list(csv.DictReader((path/'extra.csv').read_text().splitlines()))
    bins=list(csv.DictReader((path/'bins.csv').read_text().splitlines()))
    assert len(trials)==16 and {r['id'] for r in bins}=={'20','25'}
    rows=[]
    for line in cases:
        i,e,p,q,kind,n,low,high=line.split()
        p,q=int(p),int(q)
        b=[(int(r['count']),int(r['frequency'])) for r in bins if r['id']==i]
        assert len(b)==len(dict(b)) and all(0<=x<=p and v>0 for x,v in b)
        assert sum(v for _,v in b)==p*q
        a,d=((r+(1 if k=='S' else -1))//2 for r,k in zip([p,q],kind))
        assert sum(x*v for x,v in b)==p*a*d
        assert sum(v for x,v in b if x<=int(low))==int(ref[i]['sparse'])
        assert sum(v for x,v in b if x>=int(high))==int(ref[i]['dense'])
        digest=hashlib.sha256(''.join(f'{x} {v}\n' for x,v in b).encode()).hexdigest()
        t=[r for r in trials if r['id']==i]
        assert all(r['sha256']==digest and r['band']=='12' and float(r['seconds'])>0
                   and int(r['peak_kib'])>0 for r in t)
        assert {(int(r['round']),int(r['slot']),r['method']) for r in t}=={
            (j,k,['prior','narrow'][(j+k)%2]) for j in range(4) for k in range(2)}
        rec=dict(id=i,band=e,starts=p*q)
        for m in ('prior','narrow'):
            rec[m]=median(float(r['seconds']) for r in t if r['method']==m)
            rec[m+'_mib']=median(int(r['peak_kib']) for r in t if r['method']==m)/1024
        rows.append(rec)
        print(rec,flush=True)
    return rows


def run(path=None):
    exe=None
    if path:
        exe=compile_engine(path,'follow.cpp')
        with (path/'follow.csv').open('x') as f:
            measure(exe,True,METHODS,f)
    rows=audit((path or ROOT)/'follow.csv',True,METHODS)
    return rows,extra(exe,path or ROOT)


if __name__=='__main__':
    import sys
    if len(sys.argv)==1:
        run()
    else:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as tmp:
            run(Path(tmp))
            assert (Path(tmp)/'bins.csv').read_bytes()==(ROOT/'bins.csv').read_bytes()
