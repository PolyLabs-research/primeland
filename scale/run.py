"""Reproduce inputs, audit exact counts, and summarise the large-grid run."""
import argparse
import csv
import io
import os
from pathlib import Path
import subprocess
import tempfile
from cases import ROOT,jobs
from small import direct,examples

METHODS=('scalar','mean','vector','packed','tiled','refine')
HEADER='id,method,clear,sparse,dense,seconds,whole\n'


def parse(text):
    records={}
    for row in csv.DictReader(io.StringIO(text)):
        key=(int(row['id']),row['method'])
        assert key not in records
        records[key]=tuple(int(row[k]) for k in ('clear','sparse','dense'))+(float(row['seconds']),int(row['whole']))
    return records


def summarise(cases,data):
    rows=parse(data)
    assert set(rows)=={(i,m) for i in range(18) for m in METHODS if m!='scalar' or i in (3,12)}
    for i,e,p,q,*_ in cases:
        for m in METHODS:
            if (i,m) not in rows:
                continue
            clear,low,high,seconds,whole=rows[i,m]
            assert seconds>0 and 0<=clear<=p*q-low-high
            assert (low,high)==rows[i,'vector'][1:3]
            assert 0<=whole<=low+high and (m=='refine' or whole==0)
            if m in ('scalar','vector','tiled'):
                assert clear==0
        assert rows[i,'refine'][0]>=rows[i,'packed'][0]
    result=io.StringIO()
    w=csv.writer(result,lineterminator='\n')
    w.writerow(('band,ratio,grids,starts,sparse,dense,mean_clear,packed_clear,refine_clear,whole,individual,'
                'mean_pct,packed_pct,refine_pct,individual_pct,mean_s,vector_s,packed_s,tiled_s,refine_s,'
                'best_scan_s,vector_over_mean,vector_over_packed,best_scan_over_refine').split(','))
    panels=[cases[i:i+3] for i in range(0,18,3)]+[cases[:9],cases[9:],cases]
    for panel in panels:
        idx=[r[0] for r in panel]
        e=panel[0][1] if len(panel)<18 else 'all'
        ratio=f'{panel[0][3]/panel[0][2]:.5f}' if len(panel)==3 else 'all'
        size=sum(r[2]*r[3] for r in panel)
        def total(method,col):
            return sum(rows[i,method][col] for i in idx)
        mean,packed,refine=(total(m,0) for m in ['mean','packed','refine'])
        whole=total('refine',4)
        individual=size-refine-whole
        mt,vt,pt,tt,rt=(total(m,3) for m in ['mean','vector','packed','tiled','refine'])
        best=sum(min(rows[i,m][3] for m in ('tiled','vector')) for i in idx)
        w.writerow([e,ratio,len(idx),size,total('vector',1),total('vector',2),mean,packed,refine,whole,individual,
                    *(f'{100*x/size:.6f}' for x in [mean,packed,refine,individual]),
                    *(f'{x:.7f}' for x in [mt,vt,pt,tt,rt,best]),
                    f'{vt/mt:.4f}',f'{vt/pt:.4f}',f'{best/rt:.4f}'])
    for m in ['mean','packed','refine']:
        print('Minimum certified percentage and case',m,
              min((100*rows[i,m][0]/(p*q),i) for i,_,p,q,*_ in cases))
    for i in (3,12):
        print('Scalar time ratios on case',i,
              {m:round(rows[i,'scalar'][3]/rows[i,m][3],3) for m in METHODS[1:]})
    print('Range of speed ratios against faster scan',*[fn(min(rows[i,m][3] for m in ('tiled','vector'))/
          rows[i,'refine'][3] for i in range(18)) for fn in (min,max)])
    return result.getvalue()


def check_repeats(saved):
    from statistics import median
    expected=parse(saved)
    seen={}
    with (ROOT/'repeat.csv').open() as fp:
        for r in csv.DictReader(fp):
            i,m,j=int(r['id']),r['method'],int(r['trial'])
            assert (i,m,j) not in seen
            assert tuple(int(r[k]) for k in ('clear','sparse','dense','whole'))==expected[i,m][:3]+expected[i,m][4:]
            seen[i,m,j]=float(r['seconds'])
    assert len(seen)==24
    for i in (3,6,12,17):
        t,s=(median(seen[i,m,j] for j in range(3)) for m in ('tiled','refine'))
        print(f'Repeat {i} median tiled {t:.5f}s and refined {s:.5f}s, ratio {t/s:.3f}')


def check_small():
    toy=list(examples())
    expect={r[0]:direct(r) for r in toy}
    inp=''.join(' '.join(map(str,r))+'\n' for r in toy)
    with tempfile.TemporaryDirectory() as folder:
        for method in METHODS:
            exe=str(Path(folder)/method)
            subprocess.run(['g++','-std=c++17','-O3','-march=native','-Wall','-Wextra',
                            '-fopenmp',str(ROOT/(method+'.cpp')),'-o',exe],check=True)
            output=subprocess.check_output([exe],text=True,input=inp,env=dict(os.environ,OMP_NUM_THREADS='3'))
            rows=parse(HEADER+output)
            for r in toy:
                assert rows[r[0],method][:3]+rows[r[0],method][4:]==expect[r[0]][method]
    print('All six implementations match direct enumeration on seven small cases.')


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true',help='also rerun all timed searches')
    parser.add_argument('--data-only',action='store_true',help='skip C++ tests on machines without AVX-512')
    args=parser.parse_args()
    subprocess.run(['sha256sum','-c','plan.sha256','follow.sha256'],cwd=ROOT,check=True)
    cases=list(jobs())
    assert ''.join(' '.join(map(str,r))+'\n' for r in cases)==(ROOT/'inputs.txt').read_text()
    saved=(ROOT/'measurements.csv').read_text()
    summary=summarise(cases,saved)
    assert summary==(ROOT/'summary.csv').read_text()
    print(summary)
    check_repeats(saved)
    if not args.data_only:
        check_small()
    if args.full:
        out=HEADER+subprocess.check_output(['bash','bench.sh',*METHODS],cwd=ROOT,text=True)
        expected=parse(saved)
        actual=parse(out)
        assert {k:v[:3]+v[4:] for k,v in actual.items()}=={k:v[:3]+v[4:] for k,v in expected.items()}
        print(summarise(cases,out))
        with Path('scale-retime.csv').open('x') as f:
            f.write(out)


if __name__=='__main__':
    main()
