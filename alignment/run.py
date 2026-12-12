"""Rebuild all counts, check the saved measurements, optionally re-time."""
import argparse
import csv
import io
from collections import defaultdict
from statistics import mean, median
from subprocess import run
from tempfile import TemporaryDirectory
from pathlib import Path

from cases import jobs, ROOT
from small import small

RULES = ['q','eight','both','shift','centre','full']
SIDES = ['sparse','dense']
HEADER = ['id','starts','budget']+[f'{rule}_{s}' for rule in ['full']+RULES[:-1] for s in SIDES]
TIME = ['id','round','method','sparse','dense','select_s','total_s']


def read_counts(data):
    return [{k:int(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(data))]


def summary(data, cases):
    rows=read_counts(data)
    assert len(rows)==len(cases)==72
    for i,r in enumerate(rows):
        _,_,p,q,*_=cases[i]
        assert r['id']==i and r['starts']==p*q and r['budget']==p*(q//100)
        for s in SIDES:
            assert all(0<=r[f'{key}_{s}']<=min(r['budget'],r[f'full_{s}']) for key in RULES[:-1])
    out=io.StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow('band,tail,rule,nonempty,starts,budget,events,hits,capture_pct,equal_grid_pct,precision_pct,wins_over_q,ties_with_q'.split(','))
    for e in [8,9,10,'all']:
        panel=[r for r in rows if e=='all' or cases[r['id']][1]==e]
        for s in SIDES:
            event='full_'+s
            valid=[r for r in panel if r[event]]
            starts,budget,events=(sum(r[k] for r in panel) for k in ('starts','budget',event))
            for rule in RULES[:-1]:
                key=rule+'_'+s
                hits=sum(r[key] for r in panel)
                wins=sum(r[key]>r['q_'+s] for r in valid)
                ties=sum(r[key]==r['q_'+s] for r in valid)
                equal=mean(r[key]/r[event] for r in valid)
                w.writerow([e,s,rule,len(valid),starts,budget,events,hits,
                            f'{100*hits/events:.6f}',f'{100*equal:.6f}',f'{100*hits/budget:.6f}',wins,ties])
    return out.getvalue()


def timings(text,data):
    rows=read_counts(data)
    records=defaultdict(list)
    seen=set()
    for r in csv.DictReader(io.StringIO(text)):
        i,rep,k=(int(r[f]) for f in TIME[:3])
        assert (i,rep,k) not in seen
        seen.add((i,rep,k))
        for s in SIDES:
            assert int(r[s])==rows[i][RULES[k]+'_'+s]
        select,total=float(r['select_s']),float(r['total_s'])
        assert 0<=select<total
        records[i,k].append((select,total))
    assert seen=={(i,r,k) for i in range(72) if i%24<3 for r in range(3) for k in range(6)}
    for band in range(3):
        print(f'10^{8+band} median seconds (selection, total) and full / total')
        for k,rule in enumerate(RULES):
            times=[records[24*band+j,k] for j in range(3)]
            select,total=(median(median(t[a] for t in reps) for reps in times) for a in range(2))
            full=median(median(t[1] for t in records[24*band+j,5]) for j in range(3))
            print(f'{rule:8s} {select:.6f} {total:.6f} {full/total:.2f}x')


def bounds(certified,clock,data):
    reference=read_counts(data)
    result=read_counts(certified)
    assert len(result)==144
    for j,r in enumerate(result):
        i=j//2
        assert r['id']==i and r['starts']==reference[i]['starts']
        assert r['groups']==32 if j%2==0 else r['groups']>32
        for s in SIDES:
            assert r[s]==reference[i]['full_'+s]
            assert 0<=r['safe_both']<=r['safe_'+s]<=r['starts']-r[s]
    measured={}
    for r in csv.DictReader(io.StringIO(clock)):
        i,j,k=(int(r[x]) for x in ['id','round','adaptive'])
        assert (i,j,k) not in measured
        assert all(int(r[s])==reference[i]['full_'+s] for s in SIDES)
        measured[i,j,k]=float(r['total_s'])
    assert set(measured)=={(i,j,k) for i in range(72) if i%24<3 for j in range(3) for k in range(2)}
    for band in range(3):
        panel=result[band*48:band*48+48]
        def fraction(rs):
            return 100*sum(r['safe_both'] for r in rs)/sum(r['starts'] for r in rs)
        full,adaptive=(median(median(measured[i,j,k] for j in range(3))
                              for i in range(24*band,24*band+3)) for k in (0,1))
        print(f'10^{8+band} certified clear at 32 and adaptive groups '
              f'{fraction(panel[::2]):.4f}% and {fraction(panel[1::2]):.4f}%. '
              f'Scan {full:.6f}s, adaptive {adaptive:.6f}s, ratio {full/adaptive:.3f}x')


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--time',type=int,metavar='CPU',help='repeat timings, save outside the archive')
    args=parser.parse_args()
    run(['sha256sum','-c','plan.sha256'],cwd=ROOT,check=True)
    run(['sha256sum','-c','control.sha256'],cwd=ROOT,check=True)
    cases=list(jobs())
    inp=''.join(' '.join(map(str,row))+'\n' for row in cases)
    assert inp==(ROOT/'inputs.txt').read_text()
    with TemporaryDirectory() as tmp:
        exe=str(Path(tmp)/'experiment')
        run(['g++','-std=c++17','-march=native','-O3','-fopenmp','-Wall','-Wextra',
             str(ROOT/'experiment.cpp'),'-o',exe],check=True)
        toy,truth=small()
        assert run([exe],input=toy,text=True,stdout=-1,check=True).stdout==truth
        def invoke(cmd,header):
            return ','.join(header)+'\n'+run(cmd,input=inp,text=True,
                                             stdout=-1,check=True).stdout
        data=invoke([exe],HEADER)
        assert data==(ROOT/'counts.csv').read_text()
        report=summary(data,cases)
        assert report==(ROOT/'summary.csv').read_text()
        print('Verified the full census, scores, selections and captures.')
        shuffle=invoke([exe,'--shuffle'],['trial','seed']+HEADER)
        assert shuffle==(ROOT/'shuffled.csv').read_text()
        for side in SIDES:
            rows=read_counts(shuffle)
            assert len(rows)==72
            hits=sum(r['both_'+side] for r in rows)
            events=sum(r['full_'+side] for r in rows)
            print(f'Shuffled {side} capture {hits}/{events} = {100*hits/events:.4f}%')
        timings((ROOT/'times.csv').read_text(),data)
        bound=str(Path(tmp)/'bound')
        run(['g++','-std=c++17','-march=native','-O3','-fopenmp','-Wall','-Wextra',
             str(ROOT/'bound.cpp'),'-o',bound],check=True)
        run([bound],input=toy,text=True,stdout=-1,check=True)
        certified=run([bound],input=inp,text=True,stdout=-1,check=True).stdout
        assert certified==(ROOT/'bound.csv').read_text()
        bounds(certified,(ROOT/'bound_times.csv').read_text(),data)
        if args.time is not None:
            fresh=invoke(['taskset','-c',str(args.time),exe,'--time'],TIME)
            timings(fresh,data)
            with Path('alignment-retime.csv').open('x') as f:
                f.write(fresh)
            extra=run(['taskset','-c',str(args.time),bound,'--time'],input=inp,
                      text=True,stdout=-1,check=True).stdout
            bounds(certified,extra,data)
            with Path('alignment-bound-retime.csv').open('x') as f:
                f.write(extra)


if __name__=='__main__':
    main()
