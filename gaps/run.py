"""Rebuild pattern counts and audit the two histogram panels."""
import argparse
import csv
import subprocess
from statistics import median
from tempfile import TemporaryDirectory
from pathlib import Path
from cases import ROOT, fresh
from larger import larger
from small import check
from layout import table

METHODS=('runs','eight','jumps')


def records(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def patterns(tmp):
    panels=[('inputs','patterns','profiles'),('repeat','repeat','repeat')]
    stats=[]
    for name in ('patterns','details'):
        exe=tmp/name
        subprocess.run(['g++','-std=c++17','-O3','-fopenmp','-Wno-return-type',
                        ROOT/(name+'.cpp'),'-o',exe],check=True)
    inputs=b''
    for filename,out,prior in panels:
        source=(ROOT.parent/'stretches'/(filename+'.txt')).read_bytes()
        inputs+=source
        table=ROOT/(out+'.csv')
        assert table.read_bytes()==subprocess.check_output([tmp/'patterns'],input=source)
        r=records(table)
        ref=records(ROOT.parent/'affine'/(prior+'.csv'))
        assert len(r)==len(ref)
        for row,old in zip(r,ref):
            assert all(row[k]==old[k] for k in ('id','p','q','N','starts'))
            assert row['events']==old['constant_runs']
            assert int(row['events'])==sum(int(row['gap'+str(i)]) for i in range(1,16))+int(row['longer'])
        stats+=r
    assert (ROOT/'details.csv').read_bytes()==subprocess.check_output([tmp/'details'],input=inputs)
    details=records(ROOT/'details.csv')
    assert len(stats)==len(details)==72
    for a,b in zip(stats,details):
        assert all(a[k]==b[k] for k in ('id','p','q','N'))
        a.update(b)
    for e in (10,11,12,None):
        s=[r for r in stats if e is None or 10**e//2<int(r['starts'])<2*10**e]
        def total(k):
            return sum(int(r[k]) for r in s)
        events=total('events')
        print(e or 'all',len(s),'grids',total('starts'),'starts',events,'events',
              total('extra_correct'),'extra correct',total('forced_starts'),'forced',
              total('repeated_1_to_7')/events,'repeat rate',
              sum(float(r['independent_repeats']) for r in s)/events,'independent')


def audit(cases,times,bins):
    t,b=records(times),records(bins)
    assert len(t)==len(cases)*9
    assert {int(r['id']) for r in b}=={c[0] for c in cases}
    rows=[]
    for i,e,p,q,kind,n,_,_ in cases:
        assert all(pow(n,(r-1)//2,r)==(1 if s=='S' else r-1) for r,s in zip((p,q),kind))
        hits=[(int(row['count']),int(row['frequency'])) for row in b if int(row['id'])==i]
        assert len(hits)==len(dict(hits)) and all(0<=x<=p and f>0 for x,f in hits)
        assert sum(f for _,f in hits)==p*q
        a,d=((r+(1 if s=='S' else -1))//2 for r,s in zip((p,q),kind))
        assert sum(x*f for x,f in hits)==p*a*d
        trials=[r for r in t if int(r['id'])==i]
        assert {(int(r['rep']),int(r['slot']),r['method']) for r in trials}=={
            (j,k,METHODS[(i+j+k)%3]) for j in range(3) for k in range(3)}
        assert all(float(r['seconds'])>0 for r in trials)
        rec=dict(id=i,band=e,p=p,q=q,kind=kind,starts=p*q,bins=len(hits))
        for m in METHODS:
            rec[m]=median(float(r['seconds']) for r in trials if r['method']==m)
        rows.append(rec)
    for e in sorted({r['band'] for r in rows}):
        group=[r for r in rows if r['band']==e]
        sums=[sum(r[m] for r in group) for m in METHODS]
        print(e,'starts',sum(r['starts'] for r in group),'bins',sum(r['bins'] for r in group),
              [round(s,6) for s in sums],'ratios',[round(s/sums[2],4) for s in sums[:2]],
              'wins',sum(r['jumps']<min(r['eight'],r['runs']) for r in group))
    return rows


def run(full=False):
    assert table()==(ROOT/"layout.csv").read_text()
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','methods.sha256','larger.sha256'],
                   cwd=ROOT,check=True)
    with TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        patterns(tmp)
        check()
        for prefix,filename,cases in [('', 'inputs', fresh()),('large-', 'larger',larger())]:
            data=(ROOT/(filename+'.txt')).read_text()
            assert ''.join(' '.join(map(str,c))+'\n' for c in cases)==data
            bins=ROOT/(prefix+'bins.csv')
            audit(cases,ROOT/(prefix+'times.csv'),bins)
            if full:
                with (tmp/'time').open('w') as f:
                    subprocess.run(['bash','bench.sh',tmp/'bins'],cwd=ROOT,check=True,
                                   input=data,text=True,stdout=f)
                assert bins.read_bytes()==(tmp/'bins').read_bytes()
                audit(cases,tmp/'time',tmp/'bins')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    run(parser.parse_args().full)
