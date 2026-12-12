"""Repeat on a further grid and compare scheduling under two CPU placements."""
import os
from time import monotonic
from diagnostics import build
from run import ROOT,Path,TemporaryDirectory,subprocess,csv,sys,median,hashlib

STRETCHES=ROOT.parent/'stretches'
CASE,=[line for line in (STRETCHES/'inputs.txt').read_text().splitlines() if line.startswith('41 ')]
PRIOR,=[r for r in csv.DictReader((STRETCHES/'grids.csv').read_text().splitlines()) if r['id']=='41']
FIELDS='round workers slot method seconds peak_kib sha256'.split()


def order():
    for rnd in range(3):
        for n in ([8,16] if rnd%2==0 else [16,8]):
            for j in range(3):
                yield rnd,n,j,['prior','static','dynamic'][(j+rnd)%3]


def frequency(cpu):
    path=f'/sys/devices/system/cpu/cpu{cpu}/cpufreq/scaling_cur_freq'
    try:
        return int(Path(path).read_text())
    except (OSError,ValueError):
        return ''


def measure(tmp):
    engines={m:build(tmp/m,m=='static',False) for m in ('static','dynamic')}
    saved=None
    with (tmp/'balance.csv').open('x') as f,(tmp/'clock.csv').open('x') as g:
        times=csv.writer(f,lineterminator='\n')
        clocks=csv.writer(g,lineterminator='\n')
        times.writerow(FIELDS)
        clocks.writerow(['round','workers','slot','method','elapsed']+[f'cpu{i}_kHz' for i in range(16)])
        for rnd,n,j,m in order():
            env=dict(os.environ,OMP_NUM_THREADS=str(n),OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true',
                     OMP_PLACES='{0}:'+str(n)+':1')
            cmd=[engines.get(m,engines['dynamic']),'prior' if m=='prior' else '1024']
            t0=monotonic()
            with subprocess.Popen(cmd,env=env,text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE) as worker:
                data=CASE+'\n'
                while True:
                    try:
                        out,_=worker.communicate(input=data,timeout=0.25)
                        break
                    except subprocess.TimeoutExpired:
                        data=None
                        clocks.writerow([rnd,n,j,m,f'{monotonic()-t0:.5f}']+
                                        [frequency(i) if i<n else '' for i in range(16)])
                if worker.returncode!=0:
                    raise RuntimeError(worker.returncode)
            header,h=out.split('\n',1)
            seconds,peak=header.split()
            if saved is None:
                saved=h
                (tmp/'case41.csv').write_text('count,frequency\n'+h.replace(' ',','))
            if saved!=h:
                raise ValueError('Mismatch')
            times.writerow([rnd,n,j,m,seconds,peak,hashlib.sha256(h.encode()).hexdigest()])
            f.flush()
            g.flush()


def audit(base):
    _,_,p,q,kind,_,l,u=CASE.split()
    p,q,l,u=map(int,(p,q,l,u))
    bins=[(int(r['count']),int(r['frequency'])) for r in csv.DictReader((base/'case41.csv').read_text().splitlines())]
    assert len(dict(bins))==len(bins) and all(0<=x<=p and f>0 for x,f in bins)
    assert sum(y for _,y in bins)==p*q
    a,b=((r+(1 if s=='S' else -1))//2 for r,s in zip((p,q),kind))
    assert sum(x*y for x,y in bins)==p*a*b
    assert sum(y for x,y in bins if x<=l)==int(PRIOR['sparse'])
    assert sum(y for x,y in bins if x>=u)==int(PRIOR['dense'])
    digest=hashlib.sha256(''.join(f'{x} {y}\n' for x,y in bins).encode()).hexdigest()
    times=list(csv.DictReader((base/'balance.csv').read_text().splitlines()))
    assert len(times)==18 and all(r['sha256']==digest and float(r['seconds'])>0 and int(r['peak_kib'])>0 for r in times)
    assert [tuple(r[k] for k in FIELDS[:4]) for r in times]==[tuple(map(str,t)) for t in order()]
    clocks=list(csv.DictReader((base/'clock.csv').read_text().splitlines()))
    for n in [8,16]:
        for m in ['prior','static','dynamic']:
            t=[r for r in times if int(r['workers'])==n and r['method']==m]
            c=[r for r in clocks if int(r['workers'])==n and r['method']==m]
            speeds=[]
            for start in range(0,n,8):
                vals=[int(r[key]) for r in c for i in range(start,start+8) if r[key:=f'cpu{i}_kHz']]
                speeds.append(round(median(vals)/1e6,3) if vals else None)
            print(n,m,[float(r['seconds']) for r in t],median(float(r['seconds']) for r in t),
                  'MiB',median(int(r['peak_kib']) for r in t)/1024,'GHz',speeds)


if __name__=='__main__':
    subprocess.run(['sha256sum','--quiet','-c','balance-plan.sha256'],cwd=ROOT,check=True)
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as tmp:
            measure(Path(tmp))
            audit(Path(tmp))
            assert (Path(tmp)/'case41.csv').read_bytes()==(ROOT/'case41.csv').read_bytes()
    else:
        audit(ROOT)
