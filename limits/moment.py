"""Compute exact sums for a window of width p from two shorter cycles."""
from fractions import Fraction
from sweep import (HERE,Path,TemporaryDirectory,csv,sys,subprocess,grids,read)
from targets import NEW,make_case,new_case,params,totals,ten_hist

METRICS='A B first second long_square centre seconds peak_kib'.split()
FIELDS=['grid','p','q','N']+METRICS


def compile_moments(tmp,sanitize=False):
    exe=tmp/'moments'
    flags=['-O3','-march=native']
    if sanitize:
        flags=['-O1','-fsanitize=address,undefined','-fno-sanitize-recover=all','-no-pie']
    subprocess.run(['g++','-std=c++17','-Wall','-Wextra',*flags,HERE/'moments.cpp','-o',exe],check=True)
    return exe


def execute(exe,case,label):
    p,q,n,*_=params(case)
    result=subprocess.check_output([exe],input=f'{p} {q} {n}\n',text=True).split()
    assert len(result)==len(METRICS)
    return dict(zip(FIELDS,[label,str(p),str(q),str(n)]+result))


def stats(row):
    p,q,a,b,first,second,long_sq=[int(row[k]) for k in ['p','q','A','B','first','second','long_square']]
    mu=Fraction(first,p*q)
    var=Fraction(second,p*q)-mu**2
    both=Fraction(a*b*(q-a)*(q-b),q*q*(q-1))
    short=Fraction(first,p*q)+Fraction(a*(a-1)*(long_sq-p*b),p*q*(p-1))-mu**2
    assert var>=0 and both>0 and short>=0
    return mu,var,both,short


def validate(row,case,hist=None):
    p,q,n,a,b=params(case)
    assert [int(row[k]) for k in ['p','q','N','A','B','first']]==[p,q,n,a,b,p*a*b]
    assert float(row['seconds'])>0 and int(row['peak_kib'])>0
    assert 0<=int(row['centre'])<=a
    if hist is not None:
        assert totals(hist,case)==(int(row['second']),int(row['centre']))
    stats(row)


def display(row):
    mu,var,both,short=stats(row)
    print(row['grid'],int(row['p'])*int(row['q']),'starts, mean',round(float(mu),5),
          'sd',round(float(var)**0.5,5),'variance ratios (both, short)',
          round(float(var/both),7),round(float(var/short),7),
          row['seconds'],'s',round(int(row['peak_kib'])/1024,2),'MiB',flush=True)


def panel(refbase):
    for case,hist in grids(False)+grids(True):
        yield case.split()[0],case,hist
    for key in NEW:
        yield key,new_case(key),ten_hist(refbase) if key=='10T' else None


def measure(tmp,refbase):
    exe=compile_moments(tmp)
    with (tmp/'moments.csv').open('x') as f:
        writer=csv.DictWriter(f,fieldnames=FIELDS,lineterminator='\n')
        writer.writeheader()
        for label,case,hist in panel(refbase):
            r=execute(exe,case,label)
            validate(r,case,hist)
            writer.writerow(r)
            f.flush()
            display(r)


def check(base):
    rows=read(base/'moments.csv')
    expected=list(panel(base))
    assert len(rows)==len(expected)==9
    for row,(name,case,hist) in zip(rows,expected):
        assert row['grid']==name
        validate(row,case,hist)
        display(row)


def verify():
    subprocess.run(['sha256sum','--quiet','-c','scale-plan.sha256','stress.sha256','moment.sha256'],cwd=HERE,check=True)


if __name__=='__main__':
    verify()
    if len(sys.argv)==1:
        check(HERE)
    elif sys.argv[1:]==['--full']:
        with TemporaryDirectory() as tmp:
            measure(Path(tmp),HERE)
    elif len(sys.argv)==4:
        case=make_case(*map(int,sys.argv[1:]))
        with TemporaryDirectory() as tmp:
            r=execute(compile_moments(Path(tmp)),case,'custom')
        validate(r,case)
        display(r)
        print('Exact mean and variance',*stats(r)[:2])
    else:
        sys.exit('Usage: moment.py [--full | p q N]')
