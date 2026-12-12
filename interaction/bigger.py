"""Predict a budget from integer weights. Generate fresh and archive checks."""
from design import HERE,OLD,design,read,populations,prime
from model import geometry
from run import integrity
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from functools import lru_cache
import subprocess,os,csv,io,sys

BUDGETS=['b64','b512','b4096','sqrt','chosen']
FIELDS=['p','q','band','target100','half','cut','count','weight','mass','whole',*BUDGETS]


def new():
    used={z for part in design().values() for p,q,_,_ in part for z in (p,q)}
    used.update(int(r[k]) for r in populations() for k in ('p','q'))
    def pick(t):
        r=t+1
        while r in used or not prime(r):
            r+=1
        used.add(r)
        return r
    for start in (50000,100000,200000):
        for i in range(40):
            p=pick(start*(400+i)//400)
            t=(105,160,240,540)[i%4]
            q=pick(p*t//100)
            yield p,q,start,t,None


def original(r):
    p,q,t=map(int,(r['p'],r['q'],r['target100']))
    w=int(r['SS'])-int(r['SN'])-int(r['NS'])+int(r['NN'])
    return p,q,0,t,w


def archive():
    for r in read(OLD/'additional.csv')+read(OLD/'population.csv')[-4:]:
        yield original(r)


@lru_cache(None)
def coeffs():
    # Limit memory to the largest field needed for p, not q.
    return geometry(1000000)


def budget(p):
    import model
    model.phi,model.product=coeffs()
    w=[0]+[t for b,t in model.weights(p,p-1)]
    from bisect import bisect_left
    half=bisect_left(w,(w[-1]+1)//2)
    cut=bisect_left(w,(4*w[-1]+4)//5)
    n=sum(model.phi[1:cut+1])
    return [half,cut,n,w[cut],w[-1]]


def execute(exe,rows):
    meta=[budget(p) for p,q,b,t,v in rows]
    inputs=''.join(f'{p} {q} {int(v is None)} 64 512 4096 {isqrt(p)} {e[1]}\n'
                   for (p,q,b,t,v),e in zip(rows,meta,strict=True))
    env=dict(os.environ,OMP_DYNAMIC='FALSE')
    env.setdefault('OMP_NUM_THREADS','12')
    lines=subprocess.check_output([exe],text=True,input=inputs,env=env).splitlines()
    for row,coeff,line in zip(rows,meta,lines,strict=True):
        p,q,b,t,v=row
        i,j,*items=map(int,line.split())
        assert (i,j)==(p,q) and len(items)==12
        z=[(a<<40)+l for a,l in zip(items[::2],items[1::2])]
        if v is not None:
            assert z[0]==0
            z[0]=v
        yield [p,q,b,t,*coeff,*z]


def compile_cpp(tmp,sanitize=False):
    path=Path(tmp)/'large'
    opt=['-O3','-march=native'] if not sanitize else [
        '-O1','-fsanitize=address,undefined','-fno-sanitize-recover=all','-no-pie']
    subprocess.run(['g++','-Wall','-Wextra','-Wno-return-type','-fopenmp',
                    '-std=c++17',*opt,HERE/'bigger.cpp','-o',path],check=True)
    return path


def generate(exe,name,rows):
    path=HERE/(name+'.csv')
    stream=io.StringIO()
    out=csv.writer(stream,lineterminator='\n')
    out.writerow(FIELDS)
    out.writerows(execute(exe,rows))
    if path.exists():
        assert stream.getvalue().encode()==path.read_bytes()
        print('Reproduced',name,flush=True)
    else:
        with path.open('xb') as f:
            f.write(stream.getvalue().encode())
        print('Generated',name,flush=True)


if __name__=='__main__':
    integrity('plan.sha256','rules.sha256','extension.sha256')
    with TemporaryDirectory() as tmp:
        exe=compile_cpp(tmp)
        for name in sys.argv[1:] or ['new','archive']:
            generate(exe,name,list({'new':new,'archive':archive}[name]()))
