"""Check both panels and optionally rerun all the counters."""
import argparse
from pathlib import Path
import csv
import io
import subprocess
from statistics import median
from cases import panel,ROOT
from repeat_cases import repeat_cases

MAIN=['fixed','selector','fold','two','four','map2','map4']
REPEAT=['fold','two','map2','end']


def text_table(rows):
    out=io.StringIO()
    w=csv.DictWriter(out,fieldnames=rows[0].keys(),lineterminator='\n')
    w.writeheader()
    for row in rows:
        w.writerow({k:f'{v:.9f}' if isinstance(v,float) else v for k,v in row.items()})
    return out.getvalue()


def analyse(cases,reference,timings,methods,reps):
    scans=list(csv.reader(io.StringIO(reference)))
    runs=list(csv.DictReader(io.StringIO(timings)))
    assert len(scans)==len(cases)
    size=reps*len(methods)
    assert len(runs)==size*len(cases)
    records=[]
    for index,(case,scan) in enumerate(zip(cases,scans)):
        i,e,p,q,kind,n,lo,hi=case
        retained=(p+1)//2*q
        assert int(scan[0])==i and scan[1]=='scan'
        sparse,dense=map(int,scan[3:5])
        assert 0<=sparse+dense<=p*q
        block=runs[index*size:(index+1)*size]
        assert all(int(t['id'])==i and int(t['sparse'])==sparse and int(t['dense'])==dense for t in block)
        for j in range(reps):
            trial=[r for r in block if int(r['rep'])==j]
            assert sorted(t['method'] for t in trial)==sorted(methods)
            assert sorted(int(t['order']) for t in trial)==list(range(len(methods)))
        rec=dict(id=i,band=e,p=p,q=q,kind=kind,starts=p*q,retained=retained,sparse=sparse,dense=dense)
        for m in methods:
            sub=[t for t in block if t['method']==m]
            if methods==REPEAT:
                assert sorted(int(t['order']) for t in sub)==list(range(reps))
            times=[float(t['seconds']) for t in sub]
            assert min(times)>0
            rec[m+'_s']=median(times)
            counts={tuple(int(t[k]) for k in ('bypass','refine','individual')) for t in sub}
            assert len(counts)==1
            bypass,refine,indiv=counts.pop()
            checked=p*q if m in ('fixed','selector') else retained
            assert 0<=indiv<=refine<=checked-bypass<=checked
            if m in ('fixed','selector','fold'):
                assert not bypass
            if m in ('two','four'):
                assert refine==rec['fold_refine'] and indiv==rec['fold_individual']
            if m in ('map2','map4','end'):
                assert refine<=rec['fold_refine'] and indiv<=rec['fold_individual']
            if m=='end':
                assert bypass<=rec['map2_bypass']
            rec[m+'_bypass']=bypass
            rec[m+'_refine']=refine
            rec[m+'_individual']=indiv
        records.append(rec)
    return sorted(records,key=lambda r:r['id'])


def summary(records,methods):
    out=[]
    for e in (10,11,12,'all'):
        group=[r for r in records if e=='all' or r['band']==e]
        def total(k):
            return sum(r[k] for r in group)
        for m in methods:
            t=total(m+'_s')
            savings=100*(1-t/total('fold_s'))
            wins=sum(r[m+'_s']<r['fold_s'] for r in group)
            bypass=100*total(m+'_bypass')/total('retained')
            row=dict(band=e,method=m,grids=len(group),starts=total('starts'),sparse=total('sparse'),
                     dense=total('dense'),retained=total('retained'),bypassed=total(m+'_bypass'),
                     bypass_pct=bypass,refined=total(m+'_refine'),individual=total(m+'_individual'),
                     seconds=t,saving_vs_fold_pct=savings,wins_vs_fold=wins)
            out.append(row)
            print(f'{str(e):3} {m:8s} {t:8.4f}s  bypass {bypass:6.2f}%  saving vs fold {savings:7.2f}%  wins {wins}/{len(group)}')
    if 'fixed' in methods:
        print('Fold savings vs fixed and selector',*[100*(1-total('fold_s')/total(m+'_s')) for m in methods[:2]])
    return out


def study(repeat=False,full=False,save=False):
    prefix='repeat-' if repeat else ''
    inputs='repeat.txt' if repeat else 'inputs.txt'
    cases=repeat_cases() if repeat else panel()
    assert len(cases)==(27 if repeat else 45)
    assert ''.join(' '.join(map(str,row))+'\n' for row in cases)==(ROOT/inputs).read_text()
    ref=(ROOT/(prefix+'reference.csv')).read_text()
    times=(ROOT/('repeat-times.csv' if repeat else 'measurements.csv')).read_text()
    methods=REPEAT if repeat else MAIN
    reps=4 if repeat else 3
    records=analyse(cases,ref,times,methods,reps)
    for name,data in [('grids',records),('summary',summary(records,methods))]:
        path=ROOT/(prefix+name+'.csv')
        if save:
            with path.open('x') as f:
                f.write(text_table(data))
        else:
            assert path.read_text()==text_table(data)
    if full:
        def rebuild(name):
            return subprocess.check_output(['bash','bench.sh',name,inputs],cwd=ROOT,text=True)
        freshref=rebuild('census')
        fresh=rebuild('repeat' if repeat else 'test')
        new=analyse(cases,freshref,fresh,methods,reps)
        for a,b in zip(records,new):
            assert all(a[k]==b[k] for k in a if not k.endswith('_s'))
        summary(new,methods)
        with Path('stretches-'+prefix+'retime.csv').open('x') as f:
            f.write(fresh)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    subprocess.run(['sha256sum','-c','plan.sha256','methods.sha256','repeat.sha256'],cwd=ROOT,check=True)
    for repeat in (False,True):
        study(repeat,args.full)
