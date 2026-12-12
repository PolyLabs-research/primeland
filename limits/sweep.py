"""Run or verify the width sweeps, retaining only distinct partitions."""
import csv
import hashlib
import math
import os
from pathlib import Path
from random import Random
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'adaptive'))
from study import compile_engine,grids,read

SIZES=[1024,2048,3072,4096,6144,8192,12288,16384,24576,32768,49152,65536]
BIG=[3072,4096,6144,8192,16384,32768,65536]
LABELS='case workers round slot request'.split()
METRICS='seconds peak_kib team groups chunks widest full full_phases busy_s'.split()
FIELDS=LABELS+METRICS+['sha256']


def ceiling(p,n):
    return min(p,max(256,p//(2*n*128)*128))


def partition(p,n,w):
    while p:
        size=min(w,ceiling(p,n))
        yield size
        p-=size


def sizes(big,p,n):
    for w in (BIG if big else SIZES):
        yield w
        if w>=ceiling(p,n):
            break


def trials(big):
    rng=Random(6351055260+int(big))
    for i,(case,hist) in enumerate(grids(big)[::2] if big else grids(False)):
        ident,_,p,*_=case.split()
        choices={n:list(sizes(big,int(p),n)) for n in [8,16]}
        for v in choices.values():
            rng.shuffle(v)
        for rnd in range(3):
            for n in ([8,16] if (i+rnd)%2==0 else [16,8]):
                v=choices[n].copy()
                if rnd==1:
                    v.reverse()
                if rnd==2:
                    rng.shuffle(v)
                for slot,w in enumerate(v):
                    yield [ident,str(n),str(rnd),str(slot),str(w)],case,hist


def one(exe,case,n,w):
    env=dict(os.environ,OMP_NUM_THREADS=str(n),OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true',
             OMP_PLACES='{0}:'+str(n)+':1')
    res=subprocess.check_output([exe,str(w)],input=case+'\n',env=env,text=True)
    header,hist=res.split('\n',1)
    return header.split()+[hashlib.sha256(hist.encode()).hexdigest()],hist


def validate(row,labels,case,hist):
    assert [row[k] for k in LABELS]==labels
    assert row['sha256']==hashlib.sha256(hist.encode()).hexdigest()
    n,w=int(labels[1]),int(labels[4])
    p=int(case.split()[2])
    counts=list(partition(p,n,w))
    assert sum(counts)==p
    assert [int(row[k]) for k in ['team','chunks','widest','full','full_phases']]==[
        n,len(counts),max(counts),counts.count(w),counts.count(w)*w]
    assert int(row['groups'])>0 and int(row['peak_kib'])>0
    assert 0<float(row['busy_s'])<=n*float(row['seconds'])+1e-5


def run(base,exe,big):
    path=base/('large.csv' if big else 'screen.csv')
    with path.open('x') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(FIELDS)
        for labels,case,ref in trials(big):
            meta,hist=one(exe,case,int(labels[1]),int(labels[4]))
            if hist!=ref:
                raise ValueError(f'Histogram mismatch at {labels}')
            validate(dict(zip(FIELDS,labels+meta)),labels,case,ref)
            out.writerow(labels+meta)
            f.flush()


def audit(base,big):
    rows=read(base/('large.csv' if big else 'screen.csv'))
    schedule=list(trials(big))
    assert len(rows)==len(schedule)
    for r,(labels,case,hist) in zip(rows,schedule):
        validate(r,labels,case,hist)
    sizes_all=BIG if big else SIZES
    tables={}
    for case,_ in (grids(big)[::2] if big else grids(False)):
        ident,_,p,*_=case.split()
        for n in (8,16):
            vals=[r for r in rows if r['case']==ident and int(r['workers'])==n]
            assert len(set(r['groups'] for r in vals))==1
            table={}
            for w in sizes(big,int(p),n):
                times=[float(r['seconds']) for r in vals if int(r['request'])==w]
                assert len(times)==3
                table[w]=median(times)
            winner=min(table,key=table.get)
            early=min(w for w,t in table.items() if t<=1.02*table[winner])
            print(ident,n,'limit',ceiling(int(p),n),'best',winner,'within 2%',early,
                  'saturation penalty %',round(100*(table[max(table)]/table[winner]-1),2),
                  [round(t,4) for t in table.values()])
            tables[ident,n]={w:table[min(w,max(table))] for w in sizes_all}
    def score(w):
        return math.exp(sum(math.log(d[w]/d[3072]) for d in tables.values())/len(tables))
    best=min(sizes_all,key=score)
    print('timings relative to 3072',[(w,round(score(w),5)) for w in sizes_all])
    print('overall best',best,'within 2%',min(w for w in sizes_all if score(w)<=1.02*score(best)))
    for n in (8,16):
        totals=[sum(d[w] for (_,k),d in tables.items() if n==k) for w in sizes_all]
        print(n,'sums', [round(t,4) for t in totals], 'savings %',100*(1-totals[sizes_all.index(best)]/totals[sizes_all.index(3072)]))
    return min([w for w in sizes_all if w>3072],key=score)


def verify():
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','methods.sha256'],cwd=HERE,check=True)


def both(tmp=None):
    if tmp:
        exe=compile_engine(tmp,HERE/'engine.cpp')
    for big in (False,True):
        if tmp:
            run(tmp,exe,big)
        audit(tmp or HERE,big)


if __name__=='__main__':
    verify()
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as path:
            both(Path(path))
    else:
        both()
