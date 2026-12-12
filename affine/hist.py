"""Audit all histogram bins and optionally repeat the timing experiment."""
from csv import DictReader
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from pathlib import Path
import argparse
from check import ROOT


def read(path):
    with path.open() as f:
        return list(DictReader(f))


def audit(times, bins):
    cases = [list(map(int,(i,p,q,lo,hi)))+[kind] for line in
             (ROOT.parent/'stretches/repeat.txt').read_text().splitlines()
             for i,e,p,q,kind,n,lo,hi in [line.split()] if e=='10']
    reference = {int(r['id']):r for r in read(ROOT.parent/'stretches/repeat-grids.csv')}
    assert len(cases)==9
    methods = ['full','fold','runs']
    times,bins = read(times),read(bins)
    assert len(times)==81
    mids = {m:[] for m in methods}
    starts = 0
    for i,p,q,lo,hi,kind in cases:
        t = [r for r in times if int(r['id'])==i]
        assert len(t)==9
        assert {(int(r['rep']),int(r['slot']),r['method']) for r in t}=={
            (a,b,methods[(i+a+b)%3]) for a in range(3) for b in range(3)}
        for m in methods:
            mids[m].append(median(float(r['seconds']) for r in t if r['method']==m))
        entries = [(int(r['count']),int(r['frequency'])) for r in bins if int(r['id'])==i]
        assert len(entries)==len(dict(entries))
        assert all(0<=x<=p and y>0 for x,y in entries)
        assert sum(y for x,y in entries)==p*q
        starts+=p*q
        a,b = ((r+(1 if k=='S' else -1))//2 for r,k in zip((p,q),kind))
        assert sum(x*y for x,y in entries)==p*a*b
        assert sum(y for x,y in entries if x<=lo)==int(reference[i]['sparse'])
        assert sum(y for x,y in entries if x>=hi)==int(reference[i]['dense'])
    assert {int(r['id']) for r in bins}=={c[0] for c in cases}
    print(starts,'starts,',len(bins),'occupied bins')
    for m in methods:
        total = sum(mids[m])
        print(m, round(total,6),'s,',round(sum(mids['full'])/total,3),'x vs full,',
              round(sum(mids['fold'])/total,3),'x vs fold,',
              sum(x<y for x,y in zip(mids[m],mids['fold'])),'wins vs fold')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    args = parser.parse_args()
    run(['sha256sum','--quiet','-c','histogram.sha256'],cwd=ROOT,check=True)
    audit(ROOT/'times.csv', ROOT/'bins.csv')
    if args.full:
        with TemporaryDirectory() as tmp:
            times,bins = Path(tmp)/'times.csv',Path(tmp)/'bins.csv'
            with times.open('w') as f:
                run(['bash','time.sh',bins],cwd=ROOT,stdout=f,check=True)
            assert bins.read_bytes()==(ROOT/'bins.csv').read_bytes()
            audit(times,bins)
