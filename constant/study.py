"""Exact averages over square classes and rigorous intervals for larger grids."""
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from math import isqrt,sqrt
import csv
import os
import subprocess
import sys
from inputs import HERE,read,panel,extra,request
from diagonal import prediction,prime

CLASSES='SS SN NS NN'.split()
FIELDS=['band','target100','p','q','pS','pN','qS','qN']
OLD=HERE.parent/'decay'/'reference.csv'


def root_over(x):
    # Strict rational upper bound. The decimal conversion is for display only.
    x=F(x)
    den=10**18
    return F(isqrt(x.numerator*den*den//x.denominator)+1,den)


def norm(r):
    d=2*root_over(F(1,r))+F(1,r)
    return 2*(2*d+d*d)


def leading(p,q):
    return F(p*p,192*q)


def finite(p,q):
    h=max(0,2*p-q)
    S=p*(p-1)*(2*p-1)//6
    R=h*(h*h-1)//6
    return S,S-F(2*(S+R),p-1)


def bounds(p,q,gp,gq):
    S,T=finite(p,q)
    h=max(0,2*p-q)
    diag=lambda g,r:F(g,r*r)-1+F(2,r-1)
    center=T+S*(diag(gp,p)+diag(gq,q))
    rev=lambda m:root_over(F(m**5-m,30))
    a,b=norm(p),norm(q)
    # Each row lies in the even subspace. For the product, use the
    # weighted pairing of the two positive semidefinite envelopes.
    wBq=S+h*(h*h-1)//6-F(2*(p*(p-1)//2)**2,q-1)
    assert 0<=wBq<=2*S and T>=0
    error=(a*rev(h)+b*rev(p))*root_over(F(1,2))+b*wBq/(p-1)+a*b*T/4
    scale=F(1,64*(p-1)*(q-1))
    return max(0,(center-error)*scale),(center+error)*scale


def average(p,q,sums):
    # Unnormalised correlations run once round the (r-1)/2 shifts up to sign.
    vals=[F(x,64*p*p*q*q*((p-1)//2)*((q-1)//2)) for x in sums]
    return sum(vals)/4,vals


def unpack(lines,cases):
    for line,(e,ratio,p,q,full) in zip(lines,cases,strict=True):
        a,b,*v=map(int,line.split())
        assert (a,b)==(p,q) and len(v)==4+8*full
        sums=[(h<<40)+l for h,l in zip(v[4::2],v[5::2])]
        yield [e,ratio,p,q,*v[:4],*sums]


def save(path,lines,cases,full):
    with path.open('x') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(FIELDS+(CLASSES if full else []))
        out.writerows(unpack(lines,cases))


def parse(row):
    e,r,p,q,ps,pn,qs,qn=(int(row[k]) for k in FIELDS)
    assert prime(p) and prime(q) and p<q
    low,high=bounds(p,q,ps+pn,qs+qn)
    lead=leading(p,q)
    if p>=10000:
        assert 1-F(48,p)<=low/lead<=high/lead<=1+F(48,p)
    if 'SS' not in row:
        return (p,q,low/lead,high/lead)
    m,vals=average(p,q,[int(row[k]) for k in CLASSES])
    assert low<=m<=high and min(vals)>=0
    # For r>=7 the squared lower spectral factors are positive.
    S,T=finite(p,q)
    base=T*F(1,64*(p-1)*(q-1))
    floor=ceiling=base
    for z in (p,q):
        assert z>=7
        delta=2*root_over(F(1,z))+F(1,z)
        floor*=max(0,1-delta)**2
        ceiling*=(1+delta)**2
    assert floor<=m<=ceiling
    return p,q,m/lead,[v/lead for v in vals]


def uniform():
    # Rational inequalities used to round the universal relative bound.
    p=10000
    t=F(1,100)
    c,d=F(813,100),F(55,100)
    assert 8+12*t+8*t*t+2*t**3<c
    assert F(2,p-1)+F(19,p)<F(1,100)
    assert F(3*p,p-1)<F(301,100)
    assert F(3,10)<(d*(1-F(1,p))*(1-F(1,2*p)))**2
    assert F(1,2)<F(71,100)**2
    rem=2*c*d*F(71,100)+2*c*t*p/(p-1)+c*c/4
    assert rem<F(231,10)
    assert (F(231,10)+F(2402,100))*(1+F(1,2*p))+F(1,2)<48


def audit(base):
    uniform()
    for name,expected in [('population',panel()),('large',extra())]:
        table=read(base/(name+'.csv'))
        for row,case in zip(table,expected,strict=True):
            assert list(map(int,[row[k] for k in FIELDS[:4]]))==list(case[:4])
            p,q,x,y=parse(row)
            if name=='population':
                print(row['band'],row['target100'],p,q,'relative MSE %.10f'%float(x),
                      'relative RMS %.10f'%sqrt(x),'by class',*[round(sqrt(t),7) for t in y])
            else:
                print(p,q,'relative MSE interval',float(x),float(y))
            # Compare with the extra local identity after scoring the bounds.
            for z,k in ((p,'p'),(q,'q')):
                assert int(row[k+'S'])+int(row[k+'N'])==prediction(z)


def compile_engine(tmp,sanitize=False):
    opts=['-O3','-march=native']
    if sanitize:
        opts=['-O1','-fsanitize=address,undefined','-fno-sanitize-recover=all','-no-pie']
    exe=tmp/'pop'
    subprocess.run(['g++','-std=c++17','-Wall','-Wextra','-Wno-return-type','-fopenmp',
                    *opts,HERE/'population.cpp','-o',exe],check=True)
    return exe


def execute(exe,cases):
    env=dict(os.environ,OMP_DYNAMIC='FALSE')
    env.setdefault('OMP_NUM_THREADS','16')
    return subprocess.check_output([exe],input=request(cases),text=True,env=env).splitlines()


def integrity():
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','method.sha256'],cwd=HERE,check=True)


if __name__=='__main__':
    integrity()
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as path:
            tmp=Path(path)
            exe=compile_engine(tmp)
            for name,gen,flag in [('population',panel,1),('large',extra,0)]:
                cases=list(gen())
                path=tmp/(name+'.csv')
                save(path,execute(exe,cases),cases,flag)
                assert path.read_bytes()==(HERE/path.name).read_bytes()
                print(name,'reproduced',flush=True)
    audit(HERE)
