"""Check local choices against the census, then compare the three rerun costs."""
import csv
from statistics import median
from run import ROOT,table


def inspect_follow(path,main):
    with path.open() as f:
        raw=list(csv.DictReader(f))
    assert len(raw)==9*len(main)
    out=[]
    for r in main:
        i=r['id']
        group=[z for z in raw if int(z['id'])==i]
        result=dict(id=i,band=r['band'])
        for method in ('band','cycle','local'):
            chosen=[z for z in group if z['method']==method]
            assert len(chosen)==3 and sorted(int(z['rep']) for z in chosen)==[0,1,2]
            for z in chosen:
                assert all(int(z[key])==r[key] for key in ('sparse','dense','individual'))
                assert float(z['total_s'])>float(z['choice_s'])>=0
                assert int(z['individual'])<=int(z['split'])<=r['starts']
                if method!='local':
                    w=r['cycle_width'] if method=='cycle' else (512 if r['band']==10 else 1024)
                    assert int(z['first_width'])==w and int(z['split'])==r['split_'+str(w)]
            assert len({(z['split'],z['spans'],z['first_width']) for z in chosen})==1
            result[method+'_s']=median(float(z['total_s']) for z in chosen)
            result[method+'_split']=int(chosen[0]['split'])
            if method=='local':
                result['spans']=int(chosen[0]['spans'])
                result['local_choice_s']=median(float(z['choice_s']) for z in chosen)
        out.append(result)
    return out


def report(rows):
    summary=[]
    for band in (10,11,12,'all'):
        group=[r for r in rows if band=='all' or r['band']==band]
        s=dict(band=band,grids=len(group),mixed=sum(r['spans']>1 for r in group))
        for m in ('band','cycle','local'):
            for key in (m+'_s',m+'_split'):
                s[key]=sum(r[key] for r in group)
        for m in ('local','cycle'):
            for ref in (['band','cycle'] if m=='local' else ['band']):
                s[m+'_vs_'+ref]=100*(1-s[m+'_s']/s[ref+'_s'])
                s[m+'_wins_'+ref]=sum(r[m+'_s']<r[ref+'_s'] for r in group)
        summary.append(s)
        print(s)
    return summary


if __name__=='__main__':
    import argparse
    import subprocess
    from run import verify
    from pathlib import Path
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    subprocess.run(['sha256sum','-c','follow.sha256'],cwd=ROOT,check=True)
    _,_,main=verify()
    rows=inspect_follow(ROOT/'follow.csv',main)
    assert table(rows)==(ROOT/'local.csv').read_text()
    assert table(report(rows))==(ROOT/'local_summary.csv').read_text()
    if args.full:
        path=Path('local-retime.csv')
        with path.open('x') as f:
            subprocess.run(['bash','bench.sh','follow','inputs.txt'],cwd=ROOT,stdout=f,check=True)
        fresh=inspect_follow(path,main)
        assert all(a['local_split']==b['local_split'] and a['spans']==b['spans'] for a,b in zip(rows,fresh))
        report(fresh)
