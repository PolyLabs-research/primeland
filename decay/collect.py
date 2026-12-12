"""Measure whole prime pairs independently. Regenerate data in a scratch directory."""
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby
from tempfile import TemporaryDirectory
import argparse
import csv
import subprocess
import sys
from pathlib import Path
from design import HERE,BASE,FIELDS,read,pairs,choices

sys.path.insert(0,str(BASE))
from moment import stats
COLUMNS=['A','B','second','long_square']
FILES={'fit':range(9,13),'reserve':(13,14)}


def integrity():
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','method.sha256'],check=True,cwd=HERE)


def build(tmp,sanitize=False):
    exe=tmp/'scaled'
    args=['-O3','-march=native']
    if sanitize:
        args=['-O1','-fsanitize=address,undefined','-fno-sanitize-recover=all','-no-pie']
    subprocess.run(['g++','-std=c++17','-Wall','-Wextra','-Wno-return-type',*args,
                    HERE/'scaled.cpp','-o',exe],check=True)
    return exe


def grouped(stage):
    rows=read(HERE/'inputs.csv')
    key=lambda r:tuple(int(r[k]) for k in FIELDS[:5])
    groups=[(pair,list(batch)) for pair,batch in groupby(rows,key) if pair[0] in FILES[stage]]
    assert len(groups)==(256 if stage=='fit' else 80)
    return groups


def compute(exe,batch):
    pair,rows=batch
    p,q=pair[3:]
    text=f'{p} {q}\n'+''.join(f"{r['N']} {r['u']} {r['v']}\n" for r in rows)
    lines=subprocess.check_output([exe],input=text,text=True).splitlines()
    assert len(lines)==len(rows)
    out=[]
    for line,r in zip(lines,rows):
        n,a,b,s,t=line.split()
        assert n==r['N']
        out.append([*[r[k] for k in FIELDS],a,b,s,t])
    return out


def validate(r):
    p,q,a,b,s,t=[int(r[k]) for k in ('p','q',*COLUMNS)]
    assert (a,b)==tuple((z+1)//2-(letter=='N') for z,letter in zip((p,q),r['class']))
    assert 0<t<=p*p*q and 0<s<=p**3*q
    # The sliding sum of squares and its first moment have the same parity.
    assert (t-p*b)%2==0 and (s-p*a*b)%2==0
    r['first']=p*a*b
    assert stats(r)[1]>0


def audit(path,stage):
    rows=read(path/(stage+'.csv'))
    expected=(inp for pair in pairs() if pair[0] in FILES[stage] for inp in choices(pair))
    for r,inp in zip(rows,expected,strict=True):
        assert [r[k] for k in FIELDS]==list(map(str,inp))
        validate(r)
    assert len(rows)==(16384 if stage=='fit' else 4608)
    return rows


def measure(tmp,stage,jobs):
    exe=build(tmp)
    with (tmp/(stage+'.csv')).open('x') as f,ThreadPoolExecutor(max_workers=jobs) as pool:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(FIELDS+COLUMNS)
        for i,rows in enumerate(pool.map(lambda g:compute(exe,g),grouped(stage)),1):
            out.writerows(rows)
            f.flush()
            if i%16==0:
                print(stage,i,'pairs',flush=True)
    audit(tmp,stage)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=FILES)
    parser.add_argument('--jobs',type=int,default=4)
    parser.add_argument('--full',action='store_true')
    opts=parser.parse_args()
    integrity()
    rows=audit(HERE,opts.stage)
    print(opts.stage,len(rows),'recorded cases checked')
    if opts.full:
        with TemporaryDirectory() as work:
            tmp=Path(work)
            measure(tmp,opts.stage,opts.jobs)
            name=opts.stage+'.csv'
            assert (tmp/name).read_bytes()==(HERE/name).read_bytes()
            print('Reproduced all rows')
