"""Hold the queue and taper fixed and vary just the requested chunk size."""
from study import (HERE, Path, TemporaryDirectory, os, sys, subprocess, hashlib,
                   csv, compile_engine, grids, read, median, TIMES)

POLICIES=['1024','2048','3072','learn']
WIDTHS=TIMES+['requests1024','requests2048','requests3072','shortened']
CASE,REF=grids(True)[2]
assert CASE.startswith('25 ')


def patch(text,old,new):
    assert text.count(old)==1
    return text.replace(old,new)


def build(tmp):
    # Add one argument for the requested size and count the requests
    # before clipping. Leave the measured scan and queue implementation alone.
    header=(HERE/'queue.hpp').read_text()
    header=patch(header,'    double busy=0;', '''    int requests[3]{};
    double busy=0;''')
    header=patch(header,'Trace& stats){','Trace& stats,int nominal){')
    header=patch(header,'want=self.propose','want=nominal?nominal:self.propose')
    header=patch(header,'            double start=omp_get_wtime();',
                 '''            self.requests[want/1024-1]++;
            double start=omp_get_wtime();''')
    (tmp/'queue.hpp').write_text(header)
    src=(HERE/'engine.cpp').read_text()
    start=src.index('    Policy policy;')
    end=src.index('    Trace stats;')
    src=src[:start]+'''    int nominal=name=="learn"?0:stoi(name);
    if(nominal<0 || nominal>3072 || nominal%1024!=0) return 2;
    Policy policy=nominal?Policy::Taper:Policy::Learn;
'''+src[end:]
    src=patch(src,'queued(c,policy,stats)','queued(c,policy,stats,nominal)')
    src=patch(src,'<<w.busy','''<<w.busy<<','<<w.requests[0]<<','<<w.requests[1]<<','<<w.requests[2]''')
    (tmp/'widths.cpp').write_text(src)
    return compile_engine(tmp,tmp/'widths.cpp')


def trials():
    # Across rounds each policy follows every other policy once per pool.
    for rnd in range(4):
        for n in ((8,16) if rnd%2==0 else (16,8)):
            for slot,j in enumerate([0,1,3,2]):
                yield ['25',str(n),str(rnd),str(slot),POLICIES[(j+rnd)%4]]


def measure(tmp):
    exe=build(tmp)
    with (tmp/'widths.csv').open('x') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(WIDTHS)
        log=tmp/'log'
        for labels in trials():
            _,n,_,_,m=labels
            env=dict(os.environ,OMP_NUM_THREADS=n,OMP_DYNAMIC='FALSE',OMP_PROC_BIND='true',
                     OMP_PLACES='{0}:'+n+':1')
            answer=subprocess.check_output([exe,m,log],input=CASE+'\n',env=env,text=True)
            hdr,h=answer.split('\n',1)
            if h!=REF:
                raise ValueError('Width comparison mismatch')
            t=list(csv.reader(log.read_text().splitlines()))
            assert len(t)==int(n) and sum(int(r[1]) for r in t)==int(CASE.split()[2])
            assert all(int(r[2])==sum(map(int,r[-3:])) for r in t)
            totals=[sum(int(r[i]) for r in t) for i in (-3,-2,-1,3)]
            out.writerow([*labels,*hdr.split(),hashlib.sha256(h.encode()).hexdigest(),*totals])
            f.flush()


def audit(base):
    data=read(base/'widths.csv')
    assert len(data)==32
    for row,labels in zip(data,trials()):
        assert [row[k] for k in WIDTHS[:5]]==labels
        assert float(row['seconds'])>0 and int(row['peak_kib'])>0
        assert row['sha256']==hashlib.sha256(REF.encode()).hexdigest()
        requests=[int(row[k]) for k in WIDTHS[-4:-1]]
        assert sum(requests)>=int(row['shortened'])>=0 and min(requests)>=0
        assert sum(x*y for x,y in zip(requests,[1024,2048,3072]))>=int(CASE.split()[2])
        if labels[-1]!='learn':
            assert sum(requests)==requests[POLICIES.index(labels[-1])]
    results={}
    for n in ('8','16'):
        times={}
        for m in POLICIES:
            subset=[r for r in data if r['threads']==n and r['policy']==m]
            times[m]=median(float(r['seconds']) for r in subset)
            req=[sum(int(r[k]) for r in subset) for k in WIDTHS[-4:-1]]
            print(n,m,times[m],req,[round(100*r/sum(req),2) for r in req])
        results[n]=times
        print('Savings vs best fixed (%)',100*(1-times['learn']/min(times[m] for m in POLICIES[:3])))
    return results


if __name__=='__main__':
    subprocess.run(['sha256sum','--quiet','-c','widths-plan.sha256','widths-methods.sha256'],cwd=HERE,check=True)
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as tmp:
            measure(Path(tmp))
            audit(Path(tmp))
    else:
        audit(HERE)
