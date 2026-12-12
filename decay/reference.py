"""Separate, parameter-free check of a binary-mask reference for the error scale."""
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from pathlib import Path
from statistics import fmean as mean
from fractions import Fraction
import math
import csv
import sys
import subprocess
from design import HERE,BASE,read,RATIOS,pairs,new_pair,choices,FIELDS
from collect import COLUMNS,compute,build,validate,stats,integrity


def fresh():
    used={int(r[k]) for name in ('moments.csv','repeat.csv') for r in read(BASE/name) for k in ['p','q']}
    for row in pairs():
        used.update(row[-2:])
    for e in (10,12):
        for r in RATIOS:
            for k in range(16):
                p,q=new_pair(e,r,k,used)
                assert p not in used and q not in used and p<q
                assert 1000*abs(q*100-r*p)<=r*p and 25*abs(p*q-10**e)<=10**e
                assert p%8==1+2*(k//4) and q%8==1+2*(k%4)
                used.update([p,q])
                yield (e,r,k,p,q)


def measure(tmp,jobs=6):
    exe=build(tmp)
    todo=[(pair,[dict(zip(FIELDS,map(str,row))) for row in choices(pair)]) for pair in fresh()]
    with (tmp/'reference.csv').open('x') as f,ThreadPoolExecutor(max_workers=jobs) as pool:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(FIELDS+COLUMNS)
        for rows in pool.map(lambda t:compute(exe,t),todo):
            out.writerows(rows)
            f.flush()


def squared(p,q):
    h=max(0,2*p-q)
    s=p*(p-1)*(2*p-1)//6
    wrap=(h**3-h)//6
    return Fraction((p-3)*s-2*wrap,64*p*q*(p-1))


def check(tmp):
    rows=read(tmp/'reference.csv')
    assert len(rows)==8192
    errors=[]
    expected=(v for g in fresh() for v in choices(g))
    for row,v in zip(rows,expected,strict=True):
        assert [row[k] for k in FIELDS]==list(map(str,v))
        validate(row)
        e,r,k,p,q=v[:5]
        _,var,_,short=stats(row)
        z=float(var-short)/math.sqrt(squared(p,q))
        errors.append((e,r,z))
    for band in (0,10,12):
        for ratio in (0,*RATIOS):
            z=[x for e,r,x in errors if (not band or band==e) and (not ratio or ratio==r)]
            print(band,ratio,len(z),'rms %.6f mean %.6f within 1 and 2 %.6f %.6f'%(
                math.sqrt(mean(x*x for x in z)),mean(z),mean(abs(x)<=1 for x in z),mean(abs(x)<=2 for x in z)))


def verify():
    integrity()
    subprocess.run(['sha256sum','--quiet','-c','reference.sha256'],cwd=HERE,check=True)


if __name__=='__main__':
    verify()
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as path:
            tmp=Path(path)
            measure(tmp)
            check(tmp)
            assert (tmp/'reference.csv').read_bytes()==(HERE/'reference.csv').read_bytes()
    else:
        check(HERE)
