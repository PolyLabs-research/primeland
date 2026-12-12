"""Run each timing in a new process and check all frequencies."""
import csv
import hashlib
import os
import random
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from statistics import median

ROOT=Path(__file__).resolve().parent
GAPS=ROOT.parent/'gaps'
SIZES=['16','64','256','1024']
FIELDS='id band round slot method seconds peak_kib sha256'.split()


def compile_engine(work,src='engine.cpp',sanitize=False):
    # Keep the archived comparison routine exactly as measured in the gap study.
    before,marker,_=(GAPS/'bench.cpp').read_text().partition('int main(int argc,')
    assert marker and 'Hist grouped(' in before
    (work/'previous.hpp').write_text(before)
    exe=work/'measure'
    args=['g++','-std=c++17','-march=native','-O3','-fopenmp','-Wall','-Wextra',
          '-Wno-return-type','-Wno-maybe-uninitialized','-I',str(work),'-I',str(GAPS)]
    if sanitize:
        args+=['-O1','-fsanitize=address,undefined','-fno-sanitize-recover=all',
               '-fno-omit-frame-pointer','-no-pie']
    subprocess.run([*args,ROOT/src,'-o',exe],check=True)
    return exe


def execute(exe,method,line):
    env=dict(os.environ,OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true')
    env.setdefault('OMP_NUM_THREADS','16')
    env.setdefault('OMP_PLACES','{0}:16:1')
    output=subprocess.check_output([exe,method],env=env,input=line+'\n',text=True)
    header,hist=output.split('\n',1)
    seconds,peak=header.split()
    assert float(seconds)>0 and int(peak)>0
    return seconds,peak,hist


def panel(large):
    prefix='large-' if large else ''
    filename='larger.txt' if large else 'inputs.txt'
    cases=(GAPS/filename).read_text().splitlines()
    refs={s.split()[0]:'' for s in cases}
    with (GAPS/(prefix+'bins.csv')).open() as f:
        for r in csv.DictReader(f):
            refs[r['id']]+=r['count']+' '+r['frequency']+'\n'
    return cases,refs


def trials(large,methods):
    cases,refs=panel(large)
    rng=random.Random(1402705830153)
    for line in cases:
        i,e,*_=line.split()
        order=methods.copy()
        rng.shuffle(order)
        for rep in range(3):
            if large:
                order=order[1:]+order[:1]
            elif rep==1:
                order.reverse()
            elif rep==2:
                rng.shuffle(order)
            for j,method in enumerate(order):
                yield i,e,rep,j,method,line,refs[i]


def measure(exe,large,methods,out):
    writer=csv.writer(out,lineterminator='\n')
    writer.writerow(FIELDS)
    for i,e,rep,j,m,line,ref in trials(large,methods):
        t,rss,h=execute(exe,m,line)
        if h!=ref:
            raise ValueError(f'histogram mismatch on {i=} {e=} {m=}')
        writer.writerow([i,e,rep,j,m,t,rss,hashlib.sha256(h.encode()).hexdigest()])
        out.flush()


def audit(path,large,methods):
    with path.open() as f:
        raw=list(csv.DictReader(f))
    expected=list(trials(large,methods))
    assert len(raw)==len(expected)
    for row,(i,e,rep,j,m,_,ref) in zip(raw,expected):
        assert [row[k] for k in FIELDS[:5]]==[i,e,str(rep),str(j),m]
        assert row['sha256']==hashlib.sha256(ref.encode()).hexdigest()
        assert int(row['peak_kib'])>0 and float(row['seconds'])>0
    rows=[]
    for line in panel(large)[0]:
        i,e,p,q,*_=line.split()
        record=dict(id=i,band=e,starts=int(p)*int(q))
        for m in methods:
            times=[r for r in raw if r['id']==i and r['method']==m]
            record[m]=median(float(r['seconds']) for r in times)
            record[m+'_mib']=median(int(r['peak_kib']) for r in times)/1024
        rows.append(record)
    for band in sorted({r['band'] for r in rows}):
        subset=[r for r in rows if r['band']==band]
        for m in methods:
            total=sum(r[m] for r in subset)
            rss=max(r[m+'_mib'] for r in subset)
            wins=sum(r[m]<r['prior'] for r in subset)
            print(f'{band} {m:>6} {total:8.4f} s  max median {rss:7.2f} MiB  wins {wins}/{len(subset)}')
    return rows


def choose(rows):
    times={s:sum(r[s] for r in rows) for s in SIZES}
    return next(s for s in SIZES if times[s]<=min(times.values())*1.03)


def run(path=None):
    methods=['prior','full',*SIZES]
    if path:
        exe=compile_engine(path)
        with (path/'sweep.csv').open('x') as f:
            measure(exe,False,methods,f)
    base=path or ROOT
    small=audit(base/'sweep.csv',False,methods)
    picked=choose(small)
    print('Selected',picked,flush=True)
    comparison=['prior','full',picked]
    if path:
        with (path/'scaled.csv').open('x') as f:
            measure(exe,True,comparison,f)
    return small,audit(base/'scaled.csv',True,comparison),picked


if __name__=='__main__':
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as tmp:
            run(Path(tmp))
    else:
        run()
