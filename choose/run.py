"""Verify the archived selection study. Optionally time the full fresh panel again."""
import argparse
import csv
import io
import subprocess
from collections import Counter
from statistics import median
from pathlib import Path
from cases import ROOT,panel
from fit import WIDTHS,fit

FIXED=tuple(map(str,WIDTHS))
METHODS=(*FIXED,'size','cycle','prior')


def table(rows):
    stream=io.StringIO()
    w=csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({k:f'{v:.10f}' if isinstance(v,float) else v for k,v in r.items()})
    return stream.getvalue()


def inspect(path,cases,bands):
    with path.open() as f:
        raw=list(csv.DictReader(f))
    assert len(raw)==22*len(cases)
    out=[]
    for j,(i,e,p,q,kind,n,lo,hi) in enumerate(cases):
        scan,*rows=raw[22*j:22*j+22]
        assert scan['method']=='scan' and int(scan['id'])==i
        individual=int(rows[0]['individual'])
        split={}
        for rep in range(3):
            group=rows[rep*7:rep*7+7]
            assert {r['method'] for r in group}==set(METHODS)
            for order,r in enumerate(group):
                assert (int(r['id']),int(r['rep']),int(r['order']))==(i,rep,order)
                m=r['method']
                width=int(r['width'])
                assert width in WIDTHS and (m not in FIXED or m==str(width))
                assert r['sparse']==scan['sparse'] and r['dense']==scan['dense']
                assert int(r['individual'])==individual
                assert 0<=float(r['choice_s'])<float(r['total_s'])
                if m!='prior':
                    x=int(r['split'])
                    assert individual<=x<=p*q and split.setdefault(width,x)==x
        assert list(map(split.get,WIDTHS))==sorted(split.values())
        data=dict(id=i,band=e,p=p,q=q,kind=kind,starts=p*q,sparse=int(scan['sparse']),
                  dense=int(scan['dense']),individual=individual)
        for w in WIDTHS:
            data['split_'+str(w)]=split[w]
        for m in METHODS:
            group=[r for r in rows if r['method']==m]
            assert len({(r['width'],r['prediction']) for r in group})==1
            if m in ('size','cycle'):
                data[m+'_width']=int(group[0]['width'])
                data[m+'_pred']=float(group[0]['prediction'])
                assert 0<=data[m+'_pred']<=1
                data[m+'_cost']=median(float(r['choice_s']) for r in group)
            data['s_'+m]=median(float(r['total_s']) for r in group)
        data['fastest']=int(min(FIXED,key=lambda k:data['s_'+k]))
        data['s_best']=data['s_'+str(data['fastest'])]
        data['s_band']=data['s_'+str(bands[e])]
        for m in ('cycle','size'):
            data['s_replay_'+m]=data['s_'+str(data[m+'_width'])]+data[m+'_cost']
        out.append(data)
    return sorted(out,key=lambda r:r['id'])


def summarise(rows):
    result=[]
    for band in (10,11,12,'all'):
        group=[r for r in rows if band=='all' or r['band']==band]
        def total(k):
            return sum(r[k] for r in group)
        fixed=min(FIXED,key=lambda m:total('s_'+m))
        r=dict(band=band,grids=len(group),starts=total('starts'),events=total('sparse')+total('dense'),
               individual=total('individual'),fixed=int(fixed),cycle_cost=total('cycle_cost'),
               size_cost=total('size_cost'))
        for m in (*METHODS,'band','best','replay_cycle','replay_size'):
            r['s_'+m]=total('s_'+m)
        for m in ('prior',fixed,'band','size','best'):
            name='fixed' if m==fixed else m
            r['saving_'+name]=100*(1-r['s_cycle']/r['s_'+m])
            r['wins_'+name]=sum(z['s_cycle']<z['s_'+m] for z in group)
        for m in ('cycle','size'):
            r['hits_'+m]=sum(z[m+'_width']==z['fastest'] for z in group)
            r['near_'+m]=sum(z['s_'+str(z[m+'_width'])]<=z['s_best']*1.05 for z in group)
        r['differ']=sum(z['cycle_width']!=z['size_width'] for z in group)
        r['differ_wins']=sum(z['s_'+str(z['cycle_width'])]<z['s_'+str(z['size_width'])] for z in group)
        result.append(r)
        print(r)
        print('Choices',Counter(z['cycle_width'] for z in group),'best observed',Counter(z['fastest'] for z in group))
    return result


def verify():
    subprocess.run(['sha256sum','-c','plan.sha256'],cwd=ROOT,check=True)
    cases=panel()
    assert ''.join(' '.join(map(str,r))+'\n' for r in cases)==(ROOT/'inputs.txt').read_text()
    header,bands=fit()
    assert header==(ROOT/'fit.hpp').read_text()
    rows=inspect(ROOT/'measurements.csv',cases,bands)
    assert table(rows)==(ROOT/'choices.csv').read_text()
    assert table(summarise(rows))==(ROOT/'summary.csv').read_text()
    return cases,bands,rows


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    cases,bands,rows=verify()
    if args.full:
        out=Path('choose-retime.csv')
        with out.open('x') as f:
            subprocess.run(['bash','bench.sh','test','inputs.txt'],cwd=ROOT,stdout=f,check=True)
        fresh=inspect(out,cases,bands)
        fields=['individual','sparse','dense','size_width','cycle_width']+['split_'+m for m in FIXED]
        for a,b in zip(rows,fresh):
            assert all(a[k]==b[k] for k in fields)
        summarise(fresh)
