"""Run or verify the adaptive chunk experiment using archived histograms."""
import csv
import hashlib
import math
import os
import subprocess
import sys
from pathlib import Path
from random import Random
from statistics import median
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
WORKERS=HERE.parent/'workers'
sys.path.insert(0,str(WORKERS))
from run import compile_engine,grids
from diagnostics import build

OLD=['static','dynamic']
SCREEN=OLD+['fixed','taper','rate','learn']
LABELS=['case','threads','round','slot','policy']
TIMES=LABELS+['seconds','peak_kib','sha256']
LOG=LABELS+['cpu','phases','chunks','shortened','small','large','busy_s']


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def cases(big):
    if not big:
        return grids(False)
    original=grids(True)[1]
    extra,=[line for line in (HERE.parent/'stretches/inputs.txt').read_text().splitlines()
            if line.startswith('41 ')]
    hist=''.join(f"{r['count']} {r['frequency']}\n" for r in read(WORKERS/'case41.csv'))
    return [original,(extra,hist)]


def order(big,methods):
    rng=Random(3023019928963+int(big))
    for idx,(case,hist) in enumerate(cases(big)):
        perms={n:rng.sample(methods,len(methods)) for n in (8,16)}
        for rnd in range(4 if big else 3):
            for n in ([8,16] if (idx+rnd)%2==0 else [16,8]):
                perm=perms[n]
                if big:
                    perm=perm[rnd:]+perm[:rnd]
                elif rnd==1:
                    perm=perm[::-1]
                elif rnd==2:
                    perm=rng.sample(methods,len(methods))
                for slot,m in enumerate(perm):
                    yield [case.split()[0],str(n),str(rnd),str(slot),m],case,hist


def engines(tmp):
    exe=compile_engine(tmp,HERE/'engine.cpp')
    return {m:build(tmp/m,m=='static',False) if m in OLD else exe for m in SCREEN}


def bench(exe,tmp,stage,methods):
    with (tmp/(stage+'.csv')).open('x') as f,(tmp/(stage+'-log.csv')).open('x') as g:
        times=csv.writer(f,lineterminator='\n')
        logs=csv.writer(g,lineterminator='\n')
        times.writerow(TIMES)
        logs.writerow(LOG)
        log=tmp/'workers.txt'
        for labels,case,hist in order(stage=='test',methods):
            _,n,r,j,m=labels
            env=dict(os.environ,OMP_NUM_THREADS=n,OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true',
                     OMP_PLACES='{0}:'+n+':1')
            cmd=[exe[m],'1024'] if m in OLD else [exe[m],m,log]
            raw=subprocess.check_output(cmd,input=case+'\n',text=True,env=env)
            meta,out=raw.split('\n',1)
            if out!=hist:
                raise ValueError(f'Wrong histogram at {labels}')
            times.writerow([*labels,*meta.split(),hashlib.sha256(out.encode()).hexdigest()])
            if m not in OLD:
                logs.writerows([*labels,*row] for row in csv.reader(log.read_text().splitlines()))
                log.unlink()
            f.flush()
            g.flush()


def check(base,stage,methods):
    big=stage=='test'
    table=read(base/(stage+'.csv'))
    logs=iter(read(base/(stage+'-log.csv')))
    trials=list(order(big,methods))
    assert len(table)==len(trials)
    for row,(labels,case,hist) in zip(table,trials):
        assert [row[k] for k in LABELS]==labels
        assert int(row['peak_kib'])>0 and float(row['seconds'])>0
        assert hashlib.sha256(hist.encode()).hexdigest()==row['sha256']
        if labels[-1] in OLD:
            continue
        count=0
        for cpu in range(int(labels[1])):
            t=next(logs)
            assert [t[k] for k in LABELS]==labels and int(t['cpu'])==cpu
            p,c,s,a,b=map(int,[t[k] for k in LOG[6:-1]])
            assert 0<=s<=c and a+b<=c and min(a,b)>=0
            assert c<=p<=3072*c and 0<=float(t['busy_s'])<=float(row['seconds'])+1e-6
            if labels[-1] in ('fixed','taper'):
                assert b==0 and s==a
            count+=p
        assert count==int(case.split()[2])
    assert next(logs,None) is None
    rows=[]
    for n in ('8','16'):
        for line,h in cases(big):
            ident=line.split()[0]
            s={'case':ident,'threads':int(n)}
            for m in methods:
                subset=[r for r in table if r['threads']==n and r['case']==ident and r['policy']==m]
                assert len(subset)==(4 if big else 3)
                s[m]=median(float(t['seconds']) for t in subset)
                s[m+'_mib']=median(int(t['peak_kib']) for t in subset)/1024
            rows.append(s)
            print(ident,n,' '.join(f'{m} {s[m]:.4f}' for m in methods),flush=True)
    return rows


def select(rows):
    def score(m):
        return math.exp(sum(math.log(r[m]/r['dynamic']) for r in rows)/len(rows))
    return OLD+[min(['fixed','taper'],key=score),min(['rate','learn'],key=score)]


def study(tmp=None):
    if tmp:
        exe=engines(tmp)
        bench(exe,tmp,'screen',SCREEN)
    rows=check(tmp or HERE,'screen',SCREEN)
    methods=select(rows)
    print('Selected',methods,flush=True)
    if tmp:
        bench(exe,tmp,'test',methods)
    final=check(tmp or HERE,'test',methods)
    for n in (8,16):
        sums={m:sum(r[m] for r in final if r['threads']==n) for m in methods}
        print(n,sums,'savings vs best published and queue (%)',
              *(100*(1-sums[methods[3]]/t) for t in (min(sums[m] for m in OLD),sums[methods[2]])))
    return rows,methods,final


if __name__=='__main__':
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','methods.sha256'],cwd=HERE,check=True)
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as tmp:
            study(Path(tmp))
    else:
        study()
