"""Retest a single fixed size from the width check against learning."""
from study import (HERE, Path, TemporaryDirectory, os, sys, subprocess, hashlib,
                   csv, cases, read, median, TIMES)
from widths import build

POLICIES=['3072','learn']


def trials():
    for rnd in range(4):
        for i,(case,hist) in enumerate(cases(True)):
            for n in ((8,16) if (rnd+i)%2==0 else (16,8)):
                start=(int(rnd in (1,2))+i+int(n==16))%2
                for j in (0,1):
                    labels=[case.split()[0],str(n),str(rnd),str(j),POLICIES[start^j]]
                    yield labels,case,hist


def measure(tmp):
    exe=build(tmp)
    with (tmp/'paired.csv').open('x') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(TIMES)
        log=tmp/'workers.log'
        for labels,case,hist in trials():
            _,n,_,_,m=labels
            env=dict(os.environ,OMP_NUM_THREADS=n,OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true',
                     OMP_PLACES='{0}:'+n+':1')
            res=subprocess.check_output([exe,m,log],input=case+'\n',env=env,text=True)
            hdr,h=res.split('\n',1)
            if h!=hist:
                raise ValueError('Histogram mismatch')
            trace=list(csv.reader(log.read_text().splitlines()))
            assert len(trace)==int(n) and sum(int(t[1]) for t in trace)==int(case.split()[2])
            out.writerow([*labels,*hdr.split(),hashlib.sha256(h.encode()).hexdigest()])
            f.flush()


def audit(base):
    rows=read(base/'paired.csv')
    schedule=list(trials())
    assert len(rows)==len(schedule)==32
    for r,(labels,case,hist) in zip(rows,schedule):
        assert [r[k] for k in TIMES[:5]]==labels
        assert float(r['seconds'])>0 and int(r['peak_kib'])>0
        assert r['sha256']==hashlib.sha256(hist.encode()).hexdigest()
    for n in ('8','16'):
        a=b=wins=0
        for grid in ('3','41'):
            x,y=([float(r['seconds']) for r in rows if r['threads']==n
                  and r['case']==grid and r['policy']==m] for m in POLICIES)
            assert len(x)==len(y)==4
            a+=median(x)
            b+=median(y)
            diff=[round((v-u)*1000,1) for u,v in zip(x,y)]
            wins+=sum(v<u for u,v in zip(x,y))
            print(n,grid,'3072',median(x),'learn',median(y),'learn minus fixed (ms)',diff)
        print(n,'3072',a,'learn',b,'learning savings (%)',100*(1-b/a),'faster in',wins,'of 8')


if __name__=='__main__':
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','methods.sha256',
                    'widths-methods.sha256','paired.sha256'],cwd=HERE,check=True)
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as tmp:
            measure(Path(tmp))
            audit(Path(tmp))
    else:
        audit(HERE)
