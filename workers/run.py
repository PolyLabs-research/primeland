"""Benchmark full histogram counters in separate Linux processes."""
import argparse
import csv
import hashlib
from pathlib import Path
from random import Random
from statistics import median
from tempfile import TemporaryDirectory
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'batches'))
from measure import compile_engine,execute,panel,FIELDS

CONTROLS=['prior','bounded']
SCREEN=CONTROLS+['late','fast','private','1024','2048','4096','8192']


def grids(large):
    cases,frequencies=panel(True)
    if not large:
        return [(line,frequencies[line.split()[0]]) for line in cases if line.split()[1]=='11']
    extra={'20':'','25':''}
    with (ROOT.parent/'batches/bins.csv').open() as f:
        for row in csv.DictReader(f):
            extra[row['id']]+=row['count']+' '+row['frequency']+'\n'
    lines=cases+(ROOT.parent/'stretches/repeat.txt').read_text().splitlines()
    wanted={'20':extra['20'],'3':frequencies['3'],'25':extra['25']}
    out=[]
    for i,h in wanted.items():
        line,=[s for s in lines if s.split()[:2]==[i,'12']]
        assert h
        out.append((line,h))
    return out


def schedule(large,methods):
    rng=Random(5251163339354+int(large))
    for line,h in grids(large):
        i,e,*_=line.split()
        order=methods.copy()
        rng.shuffle(order)
        for rnd in range(3):
            if large:
                order=order[1:]+order[:1]
            elif rnd==1:
                order.reverse()
            elif rnd==2:
                rng.shuffle(order)
            for slot,m in enumerate(order):
                yield [i,e,str(rnd),str(slot),m],line,h


def time_panel(exe,large,methods,file):
    with file.open('x') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(FIELDS)
        for fields,line,h in schedule(large,methods):
            t,kib,answer=execute(exe,fields[4],line)
            if answer!=h:
                raise ValueError(f'Histogram mismatch in {fields}')
            writer.writerow([*fields,t,kib,hashlib.sha256(answer.encode()).hexdigest()])
            f.flush()


def audit(large,methods,file):
    with file.open() as f:
        results=list(csv.DictReader(f))
    trials=list(schedule(large,methods))
    assert len(results)==len(trials)==len(methods)*9
    for row,(fields,line,h) in zip(results,trials):
        assert [row[k] for k in FIELDS[:5]]==fields
        assert row['sha256']==hashlib.sha256(h.encode()).hexdigest()
        assert float(row['seconds'])>0 and int(row['peak_kib'])>0
    records=[]
    for case,_ in grids(large):
        i,band,p,q,kind,*_=case.split()
        rec=dict(id=i,band=band,p=int(p),q=int(q),kind=kind)
        for m in methods:
            runs=[r for r in results if r['id']==i and r['method']==m]
            assert len(runs)==3
            rec[m]=median(float(r['seconds']) for r in runs)
            rec[m+'_mib']=median(int(r['peak_kib']) for r in runs)/1024
        records.append(rec)
    for m in methods:
        sec=sum(r[m] for r in records)
        rss=max(r[m+'_mib'] for r in records)
        print(f'{m:8} {sec:.4f} s  {rss:.2f} MiB',flush=True)
    return records


def select(rows):
    eligible=[m for m in SCREEN[2:] if all(r[m+'_mib']<=1.25*r['bounded_mib'] for r in rows)]
    if not eligible:
        raise ValueError('No variant met the memory target')
    return min(eligible,key=lambda m:sum(r[m] for r in rows))


def results(work=None):
    exe=compile_engine(work,ROOT/'engine.cpp') if work else None
    base=work or ROOT
    out=base/'screen.csv'
    if exe:
        time_panel(exe,False,SCREEN,out)
    first=audit(False,SCREEN,out)
    picked=select(first)
    print('Selected',picked,flush=True)
    out=base/'comparison.csv'
    methods=CONTROLS+[picked]
    if exe:
        time_panel(exe,True,methods,out)
    final=audit(True,methods,out)
    for r in final:
        print(r)
        print('Time saved vs prior, bounded (%):',*(round(100*(1-r[picked]/r[m]),2) for m in CONTROLS))
        print('RSS saved vs prior (%):',round(100*(1-r[picked+'_mib']/r['prior_mib']),2))
    return first,final,picked


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','methods.sha256'],cwd=ROOT,check=True)
    if args.full:
        with TemporaryDirectory() as tmp:
            results(Path(tmp))
    else:
        results()
