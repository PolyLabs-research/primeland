"""Check the effect of the ratio approximation on the actual class means."""
import sys,subprocess,os,csv,io
from math import sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from design import design,read,OLD,HERE
from model import factor
import bigger
sys.path.append(str(OLD))
import study
from contrast import score
from fractions import Fraction as F


def measure():
    cases=[(b,t,p,q,1) for p,q,b,t in design()['scale']]
    with TemporaryDirectory() as d:
        tmp=Path(d)
        out=tmp/'combined.csv'
        exe=study.compile_engine(tmp)
        study.save(out,study.execute(exe,cases),cases,True)
        path=HERE/'combined.csv'
        if path.exists():
            assert path.read_bytes()==out.read_bytes()
        else:
            with path.open('xb') as f:
                f.write(out.read_bytes())


def limited():
    rows=read(HERE/'scale.csv')
    budgets={int(r['p']):None for r in rows}
    for p in budgets:
        budgets[p]=bigger.budget(p)[1]
    requests=[]
    for r in rows:
        p,q=int(r['p']),int(r['q'])
        cuts=[1,16,64,512,budgets[p]]
        requests.append(f'{p} {q} 0 ' + ' '.join(map(str,cuts)))
    with TemporaryDirectory() as tmp:
        exe=bigger.compile_cpp(tmp)
        env=dict(os.environ)
        env.setdefault('OMP_NUM_THREADS','12')
        raw=subprocess.check_output([exe],env=env,text=True,input='\n'.join(requests)+'\n')
    out=io.StringIO()
    writer=csv.writer(out,lineterminator='\n')
    writer.writerow(['p','q','cut','chosen'])
    for r,line in zip(rows,raw.splitlines(),strict=True):
        p,q,*vals=map(int,line.split())
        assert (p,q)==(int(r['p']),int(r['q']))
        z=[(a<<40)+b for a,b in zip(vals[::2],vals[1::2])]
        assert z[:-1]==[0]+[int(r[k]) for k in ['b1','b16','b64','b512']]
        writer.writerow([p,q,budgets[p],z[-1]])
    dest=HERE/'chosen.csv'
    if dest.exists():
        assert dest.read_text()==out.getvalue()
    else:
        with dest.open('x') as f:
            f.write(out.getvalue())


def results(rows,table,keys):
    total=[0]*(4+len(keys))
    for row,t in zip(rows,table,strict=True):
        p,q,u,classes=study.parse(row)
        assert (p,q)==(int(t['p']),int(t['q']))
        assert bigger.original(row)[-1]==int(t['whole'])
        f=factor(p,q)
        signs=[1,-1,-1,1]
        assert sum(v*s for v,s in zip(classes,signs))/4==f*int(t['whole'])
        a,b=score(row)
        S,T=study.finite(p,q)
        e=lambda r:F(study.prediction(r),r*r)-1+F(2,r-1)
        shift=(T+S*(e(p)+e(q)))/(64*(p-1)*(q-1)*study.leading(p,q))-1
        c=[x-shift for x in b]
        methods=[a,b,c]
        for key in [*keys,'whole']:
            methods.append([x-s*int(t[key])*f for x,s in zip(c,signs)])
        for i,z in enumerate(methods):
            total[i]+=sum(x*x for x in z)
    print(len(rows),'pairs',keys,'RMS ppm',*[round(1e6*sqrt(z/(4*len(rows))),6) for z in total])


def audit():
    new,raw=read(HERE/'combined.csv'),read(HERE/'scale.csv')
    assert len(new)==len(raw)==576
    for r,c in zip(raw,read(HERE/'chosen.csv'),strict=True):
        assert r['p']==c['p'] and r['q']==c['q']
        r['chosen']=c['chosen']
    results(new,raw,['b64','b512','chosen'])
    results(new[-192:],raw[-192:],['b64','b512','chosen'])
    already=read(HERE/'archive.csv')
    results(read(OLD/'additional.csv'),already[:20],['chosen'])
    results(read(OLD/'population.csv')[-4:],already[-4:],['chosen'])


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--full'])
    if len(sys.argv)>1:
        measure()
        limited()
    audit()
