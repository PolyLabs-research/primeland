"""Hold chunk size fixed. Time the two schedules and separately probe waits."""
from run import ROOT,grids,compile_engine,execute
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
import sys
import csv
import hashlib
import subprocess

SCHEDULE=['round','slot','method','seconds','peak_kib','sha256']
PROFILE=['method','thread','phases','build_wait','merge','read_wait','join_wait','elapsed','sha256']

# Instrument temporary copies of exactly the measured code.
CLOCKS="""
struct alignas(64) Probe{
    int phases=0;
    double build_wait=0,merge=0,read_wait=0,join_wait=0,elapsed=0;
};
static vector<Probe> probes(omp_get_max_threads());
"""
BEGIN="""
        Probe rec;
        double started=omp_get_wtime(),mark;
"""
END="""
        mark=omp_get_wtime();
        #pragma omp barrier
        rec.join_wait=omp_get_wtime()-mark;
        rec.elapsed=omp_get_wtime()-started;
        probes[k]=rec;
"""
OUTPUT="""
    ofstream records("probe.csv");
    records<<fixed<<setprecision(9);
    for(size_t i=0;i<probes.size();i++){
        auto& a=probes[i];
        if(a.elapsed>0) records<<i<<','<<a.phases<<','<<a.build_wait<<','<<a.merge
            <<','<<a.read_wait<<','<<a.join_wait<<','<<a.elapsed<<'\\n';
    }
"""


def patch(text,old,new):
    assert text.count(old)==1,old
    return text.replace(old,new)


def instrument(narrow,phases,main):
    narrow=patch(narrow,'#include "batch.hpp"','#include "../batches/batch.hpp"\n'+CLOCKS)
    narrow=patch(narrow,'        vector<int> current',BEGIN+'        rec.phases=r-l;\n        vector<int> current')
    narrow=patch(narrow,'#pragma omp for schedule(static)','#pragma omp for schedule(static) nowait')
    narrow=patch(narrow,'            int lo=p,hi=0;',"""
            mark=omp_get_wtime();
            #pragma omp barrier
            rec.build_wait+=omp_get_wtime()-mark;
            int lo=p,hi=0;""")
    narrow=patch(narrow,'            #pragma omp critical','            mark=omp_get_wtime();\n            #pragma omp critical')
    narrow=patch(narrow,'            #pragma omp barrier\n        }',"""
            rec.merge+=omp_get_wtime()-mark;
            mark=omp_get_wtime();
            #pragma omp barrier
            rec.read_wait+=omp_get_wtime()-mark;
        }"""+END)
    phases=patch(phases,'        Workspace w;',BEGIN+'        Workspace w;')
    phases=patch(phases,'            for(int l=0;l<p;l+=chunk)','            for(int l=0;l<p;l+=chunk){\n                rec.phases+=min(chunk,p-l);')
    phases=patch(phases,'        }else{\n            w.scan<mode>', '            }\n        }else{\n            w.scan<mode>')
    phases=patch(phases,'        #pragma omp critical','        mark=omp_get_wtime();\n        #pragma omp critical')
    phases=patch(phases,'        w.totals.merge(total);','        w.totals.merge(total);\n        rec.merge=omp_get_wtime()-mark;'+END)
    main=patch(main,'    auto elapsed=',OUTPUT+'    auto elapsed=')
    return narrow,phases,main


def build(work,static,profile):
    work.mkdir()
    narrow=(ROOT.parent/'batches/narrow.hpp').read_text()
    phases=(ROOT/'independent.hpp').read_text()
    main=(ROOT/'engine.cpp').read_text()
    if static:
        phases=patch(phases,'schedule(dynamic,1)','schedule(static,1)')
    if profile:
        narrow,phases,main=instrument(narrow,phases,main)
        phases=patch(phases,'#include "../batches/narrow.hpp"','#include "timed.hpp"')
        (work/'timed.hpp').write_text(narrow)
        main=patch(main,'ofstream records("probe.csv");',f'ofstream records("{work}/probe.csv");')
    (work/'independent.hpp').write_text(phases)
    (work/'engine.cpp').write_text(main)
    return compile_engine(work,work/'engine.cpp')


def rerun(tmp):
    case,ref=grids(True)[1]
    assert case.split()[0]=='3'
    digest=hashlib.sha256(ref.encode()).hexdigest()
    methods=['static','dynamic']
    for profile in [False,True]:
        engines={m:build(tmp/(m+str(int(profile))),m=='static',profile) for m in methods}
        with (tmp/('probe.csv' if profile else 'schedule.csv')).open('x') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(PROFILE if profile else SCHEDULE)
            for rnd in range(1 if profile else 4):
                order=(['bounded']+methods) if profile else (methods[::-1] if rnd%2 else methods)
                for slot,m in enumerate(order):
                    exe=engines['dynamic' if m=='bounded' else m]
                    seconds,kib,h=execute(exe,'bounded' if m=='bounded' else '1024',case)
                    if h!=ref:
                        raise ValueError('Diagnostic histogram mismatch')
                    if profile:
                        with (exe.parent/'probe.csv').open() as probe:
                            w.writerows([[m,*r,digest] for r in csv.reader(probe)])
                    else:
                        w.writerow([rnd,slot,m,seconds,kib,digest])
                    f.flush()


def audit(base):
    case,ref=grids(True)[1]
    digest=hashlib.sha256(ref.encode()).hexdigest()
    times=list(csv.DictReader((base/'schedule.csv').read_text().splitlines()))
    profile=list(csv.DictReader((base/'probe.csv').read_text().splitlines()))
    assert len(times)==8 and all(r['sha256']==digest for r in times+profile)
    assert {(int(r['round']),int(r['slot']),r['method']) for r in times}=={
        (i,j,['static','dynamic'][(i+j)%2]) for i in range(4) for j in range(2)}
    assert {r['method'] for r in profile}=={'bounded','static','dynamic'}
    for method in ['bounded','static','dynamic']:
        t=[float(r['seconds']) for r in times if r['method']==method]
        if t:
            print(method,t,median(t))
        workers=[r for r in profile if r['method']==method]
        assert [int(r['thread']) for r in workers]==list(range(len(workers)))
        phases=[int(r['phases']) for r in workers]
        assert sum(phases)==int(case.split()[2])
        secs=sum(float(r['elapsed']) for r in workers)
        print(method,len(workers),'workers, phases',min(phases),max(phases))
        for col in PROFILE[3:7]:
            spent=sum(float(r[col]) for r in workers)
            assert 0<=spent<=secs
            print(' ',col,round(100*spent/secs,3),'% of aggregate thread time')


if __name__=='__main__':
    subprocess.run(['sha256sum','--quiet','-c','diagnostic-plan.sha256'],cwd=ROOT,check=True)
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as tmp:
            rerun(Path(tmp))
            audit(Path(tmp))
    else:
        audit(ROOT)
