"""Additional test, chosen after inspecting population.csv."""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
from math import sqrt
import subprocess
import sys
from inputs import read,above,HERE,panel
from study import (parse,save,execute,compile_engine,integrity,
                   FIELDS)
from diagonal import prediction


def cases():
    old={(p,q) for _,_,p,q,_ in panel()}
    for i in range(20):
        t=(101,139,199,201,800)[i%5]
        p=above(60000+i*2000)
        q=above(t*p//100)
        assert (p,q) not in old
        yield 0,t,p,q,1


def energy(row,k,r):
    a,b=int(row[k+'S']),int(row[k+'N'])
    assert a+b==prediction(r)
    return F(a-b,r*r)


def score(row):
    p,q,u,y=parse(row)
    x=energy(row,'p',p)
    z=energy(row,'q',q)
    shifts=[x+z,x-z,z-x,-x-z]
    before=[t-1 for t in y]
    after=[v-d for v,d in zip(before,shifts)]
    assert sum(before)==sum(after)==4*(u-1)
    return before,after


def report(rows):
    a=b=0
    wins=worse=0
    largest=0
    for row in rows:
        before,after=score(row)
        x,y=(sum(v*v for v in values) for values in (before,after))
        a+=x
        b+=y
        wins+=int(y<x)
        worse+=sum(abs(u)>abs(v) for u,v in zip(after,before))
        largest=max(largest,*map(abs,after))
    count=4*len(rows)
    print(f'{count} classes, RMS ppm {1e6*sqrt(a/count):.4f} to {1e6*sqrt(b/count):.4f}, '
          f'factor {sqrt(a/b):.3f}, grids improved {wins}/{len(rows)}, '
          f'worse classes {worse}, largest corrected ppm {1e6*float(largest):.4f}')
    return a>=100*b,wins>=18


if __name__=='__main__':
    integrity()
    subprocess.run(['sha256sum','-c','class-plan.sha256'],cwd=HERE,check=True)
    path=HERE/'additional.csv'
    design=list(cases())
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as folder:
            tmp=Path(folder)
            lines=execute(compile_engine(tmp),design)
            save(tmp/path.name,lines,design,True)
            assert (tmp/path.name).read_bytes()==path.read_bytes()
    rows=read(path)
    for row,case in zip(rows,design,strict=True):
        assert [int(row[k]) for k in FIELDS[:4]]==list(case[:4])
    initial=read(HERE/'population.csv')
    print('Exploratory')
    report(initial)
    report(initial[-4:])
    print('Additional')
    print('Targets met',report(rows))
