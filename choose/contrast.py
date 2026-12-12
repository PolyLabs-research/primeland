"""Repeat the nine disagreements, excluding compilation and reference checks."""
from run import ROOT,verify,table
from statistics import median
from pathlib import Path
import argparse
import subprocess
import csv


def analyse(rows,path):
    ids={r['id'] for r in rows if r['cycle_width']!=r['size_width']}
    subset=''.join(s for s in (ROOT/'inputs.txt').read_text().splitlines(True) if int(s.split()[0]) in ids)
    assert subset==(ROOT/'contrast.txt').read_text()
    with path.open() as f:
        repeats=list(csv.DictReader(f))
    assert len(repeats)==16*len(ids)
    results=[]
    for i in sorted(ids):
        pair={}
        for method in ['cycle','size']:
            sub=[r for r in repeats if int(r['id'])==i and r['method']==method]
            assert sorted(int(r['rep']) for r in sub)==list(range(8))
            assert sum(int(r['order']) for r in sub)==4
            for r in sub:
                assert 0<float(r['choice_s'])<float(r['total_s'])
                assert int(r['width'])==rows[i][method+'_width']
                assert all(int(r[k])==rows[i][k] for k in ('sparse','dense','individual'))
            pair[method]=[float(r['total_s']) for r in sub]
        cost=median(pair['cycle'])
        ref=median(pair['size'])
        results.append(dict(id=i,cycle_width=rows[i]['cycle_width'],size_width=rows[i]['size_width'],
                            cycle=cost,size=ref,saving=100*(1-cost/ref),
                            faster_rounds=sum(a<b for a,b in zip(pair['cycle'],pair['size']))))
    for group in (results,[r for r in results if r['id']!=67]):
        t=sum(r['cycle'] for r in group)
        ref=sum(r['size'] for r in group)
        print('Cases, wins, cycle seconds, size seconds, saving in percent',
              len(group),sum(r['saving']>0 for r in group),t,ref,100*(1-t/ref))
    return table(results)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    _,_,rows=verify()
    assert analyse(rows,ROOT/'contrast.csv')==(ROOT/'contrast_summary.csv').read_text()
    if args.full:
        out=Path('contrast-retime.csv')
        with out.open('x') as f:
            subprocess.run(['bash','bench.sh','contrast','contrast.txt'],cwd=ROOT,stdout=f,check=True)
        print(analyse(rows,out))
