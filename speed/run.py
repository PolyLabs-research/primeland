"""Reproduce the period checks. Pass --time to save new measurements outside the archive."""
import argparse
import csv
import gzip
from collections import defaultdict, Counter
from itertools import chain
from math import gcd,isqrt
from pathlib import Path
from statistics import median
import os
import subprocess
import sys
from tempfile import TemporaryDirectory
from cases import panel,challenge
from follow import extra

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from certify import least
METHODS = ['scan','mirror_scan','rank','mirror_rank','paired']


def execute(binary, text, *args):
    return subprocess.check_output([binary,*args],input=text,text=True)


def independent(checker, first):
    # Every product of two distinct primes >=5 through 1001, including constants.
    primes=[p for p in range(5,201,2) if all(p%i for i in range(2,isqrt(p)+1))]
    cases, answers = [], []
    for p in primes:
        for q in primes:
            h=p*q
            if p>=q or h>1001:
                continue
            units=[(u,pow(u,-1,h)) for u in range(1,h) if gcd(h,u)==1]
            for n,_ in units:
                cases.append(f'audit 0 {p} {q} audit {n}\n')
                w=[0]*h
                for u,v in units:
                    w[(u+n*v)*((h+1)//2)%h]+=1
                seq=list(filter(bool,w))
                mid=len(seq)//2
                mismatch=next((j for j in range(mid) if seq[j]!=seq[j+mid]),-1)
                answers.append((len(seq),least(seq),mismatch))
    data=''.join(cases)
    checks=execute(checker,data,'check').splitlines()
    gaps=execute(first,data).splitlines()
    assert len(answers)==len(checks)==len(gaps)
    for i, (row,gap,answer) in enumerate(zip(checks,gaps,answers)):
        j,length,_,period,bad=map(int,row.split())
        idx,offset,_=map(int,gap.split())
        assert i==j==idx and (length,period)==answer[:2]
        assert bad==offset and (bad==-2 or bad==answer[2])
    print('Ordered-pair checks',len(answers),'early',sum(1<d<l for l,d,_ in answers))


def table(path,cols,rows):
    with path.open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(cols.split())
        w.writerows(rows)


def report(inputs,checks,times,out):
    samples=defaultdict(dict)
    for line in times.splitlines():
        i,m,r,c,ns,period=map(int,line.split())
        assert checks[i][3]==period and r not in samples[i,m] and 0<=r<5
        samples[i,m][r]=ns/c
    grouped=defaultdict(list)
    details=[]
    for i, ((name,shape,e,p,q,kind,n),check) in enumerate(zip(inputs,checks)):
        values=[]
        for m in range(len(METHODS)):
            a=samples.pop((i,m),{})
            if name=='main' and e>9 and m<2:
                assert not a
                values.append(None)
            else:
                assert len(a)==5
                values.append(median(a.values())/1000)
        for cl in ('all',kind):
            grouped[name,shape,e,cl].append(values)
        details.append([i,name,shape,e,p,q,kind,n,*check[1:],*values])
    assert not samples
    table(out/'paired.csv','id panel shape exponent p q class N length bound period first_offset probes '
          +' '.join(m+'_us' for m in METHODS),details)
    summary=[]
    for k,rows in grouped.items():
        means=[sum(a)/len(a) if a[0] is not None else None for a in zip(*rows)]
        ratio=[means[1]/x if means[1] else None for x in means[2:]]
        summary.append([*k,len(rows),*[round(v,5) if v is not None else '' for v in means+ratio]])
        if k[-1]=='all':
            print(*summary[-1])
    table(out/'summary.csv','panel shape exponent class cases '+' '.join(m+'_us' for m in METHODS)
          +' rank_ratio mirror_rank_ratio paired_ratio',summary)


def main():
    assert __debug__
    parser=argparse.ArgumentParser()
    parser.add_argument('--time',type=Path,metavar='NEW_DIRECTORY')
    parser.add_argument('--cpu',type=int,default=min(os.sched_getaffinity(0)))
    args=parser.parse_args()
    os.sched_setaffinity(0,{args.cpu})
    if args.time:
        args.time.mkdir(parents=True,exist_ok=False)
    subprocess.run(['sha256sum','-c','plan.sha256'],cwd=ROOT,check=True)
    old={(int(row['H']),int(row['N'])):int(row['period']) for row in
         csv.DictReader((ROOT.parent/'individual'/'early.csv').read_text().splitlines())}
    with TemporaryDirectory() as tmp:
        out=args.time or Path(tmp)
        checker,first=Path(tmp)/'bench',Path(tmp)/'first'
        for binary in (checker,first):
            subprocess.run(['g++','-std=c++17','-march=native','-O3','-Wall','-Wextra',
                            ROOT/(binary.name+'.cpp'),'-o',binary],check=True)
        independent(checker,first)
        inputs,checks,raw=[],[],[]
        for name,rows,filename,flags in [('main',list(chain(panel(),challenge())),'inputs.txt',[]),
                                         ('extra',list(extra()),'extra.txt',['all'])]:
            data=''.join(' '.join(map(str,row))+'\n' for row in rows)
            assert data==(ROOT/filename).read_text()
            test=execute(checker,data,'check',*flags).splitlines()
            gaps=execute(first,data).splitlines()
            assert len(rows)==len(test)==len(gaps)
            base=len(inputs)
            for i,(row,a,b) in enumerate(zip(rows,test,gaps)):
                j,length,bound,period,offset=map(int,a.split())
                idx,bad,count=map(int,b.split())
                assert i==idx==j and offset==bad
                shape,e,p,q,kind,n=row
                if shape=='early':
                    assert old[p*q,n]==period
                inputs.append((name,*row))
                checks.append((base+i,length,bound,period,offset,count))
            if args.time:
                for line in execute(checker,data,'time',*flags).splitlines():
                    i,rest=line.split(' ',1)
                    raw.append(f'{base+int(i)} {rest}\n')
        if args.time:
            timing=''.join(raw)
            (out/'times.txt.gz').write_bytes(gzip.compress(timing.encode(),mtime=0))
        else:
            timing=gzip.decompress((ROOT/'times.txt.gz').read_bytes()).decode()
        report(inputs,checks,timing,out)
        if not args.time:
            for name in ['summary.csv','paired.csv']:
                assert (ROOT/name).read_bytes()==(out/name).read_bytes()
            report(inputs,checks,gzip.decompress((ROOT/'repeat.txt.gz').read_bytes()).decode(),out)
            assert (ROOT/'repeat.csv').read_bytes()==(out/'summary.csv').read_bytes()
        print('Exact periods verified',len(inputs),'failed half-turns by queries',
              Counter(row[-1] for row in checks if row[-2]>=0))


if __name__=='__main__':
    main()
