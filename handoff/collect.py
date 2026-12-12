"""Collect actual paired multi-window timings from the original solver archive."""
from cases import *
from tempfile import TemporaryDirectory
from multiprocessing import get_context
import argparse
import csv
import os
import gc
import platform
import subprocess
import sys
import flint

sys.path.insert(0,str(HERE.parent/'decision'))
import legacy

ROUTES = ('original','shift','direct')
HEADER = ['source','bits','block','size','core','hits','prefix_hits','visits','products','labels','trace']
TIMES = ['source','bits','block','pass','slot','route','scan_ns','total_ns']


def write(path,header,rows):
    with path.open('x') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def worker(core, jobs, libs, out):
    os.sched_setaffinity(0,{core})
    engines=[archive.Engine(path) for path in libs]
    gc.disable()
    rows=[]
    timing=[]
    warmed=set()
    for source,bits,j,pairs in jobs:
        ns=[p*q for p,q in pairs]
        ref=engines[0].scan(ns,bits,0,True)
        assert engines[1].scan(ns,bits,0,True)==ref
        raw=[r[0] for r in ref]
        assert all(not d or d in pair for d,pair in zip(raw,pairs,strict=True))
        hits=sum(bool(d) for d in raw)
        prefix=sum(bool(r[0]) and r[1]==r[2]==0 for r in ref)
        if source=='close':
            assert prefix==len(ns)
        rows.append([source,bits,j,len(ns),core,hits,prefix,sum(r[6] for r in ref),
                     fingerprint(ns),fingerprint(pairs),fingerprint(ref)])
        if bits not in warmed:
            for engine in engines:
                engine.complete(ns[:2],bits,0)
            engines[0].complete(ns[:1],bits,2)
            warmed.add(bits)
        rng=Random(f'{SEED} order {source} {bits} {j}')
        order=list(range(3 if source=='ordinary' else 2))
        rng.shuffle(order)
        idx=list(range(len(ns)))
        for rep in range(len(order)):
            rng.shuffle(idx)
            batch=[ns[i] for i in idx]
            truth=[((pairs[i][0],1),(pairs[i][1],1)) for i in idx]
            expected=[raw[i] for i in idx]
            for slot,k in enumerate(order[rep:]+order[:rep]):
                ans,actual,(total,scan)=engines[k%2].complete(batch,bits,2 if k==2 else 0)
                assert ans==truth and (actual is None if k==2 else actual==expected)
                assert total>scan>=0 and (scan==0)==(k==2)
                timing.append([source,bits,j,rep,slot,ROUTES[k],scan,total])
                del ans,actual
    write(out/f'blocks-{core}',HEADER,rows)
    write(out/f'timing-{core}',TIMES,timing)
    print('core',core,'complete',len(jobs),'blocks',flush=True)


def compile_variants(folder, directory):
    libs=[]
    for variant in [0,1]:
        cpp=folder/f'route{variant}.cpp'
        lib=cpp.with_suffix('.so')
        cpp.write_text(legacy.source(directory/'cross_width.cpp',variant))
        subprocess.run([*archive.OLD.FLAGS,'-I'+str(archive.OLD.HEADER),str(cpp),
                        str(archive.OLD.LIB),'-l:libgmp.so.10','-o',lib],check=True)
        libs.append(lib)
    return libs


def run(directory, output, cores):
    global archive
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','before.sha256'],cwd=HERE,check=True)
    assert set(cores)<=os.sched_getaffinity(0) and len(set(cores))==len(cores)
    siblings=[Path(f'/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list').read_text() for c in cores]
    assert len(set(siblings))==len(cores)
    output.mkdir(exist_ok=True,parents=True)
    assert not any(output.iterdir())
    sys.path.insert(0,str(directory))
    import scale_config as archive
    locked=json.loads((HERE.parent/'decision/legacy.json').read_text())
    for f,h in locked.items():
        if not f.endswith('.gz'):
            assert sha256((directory/f).read_bytes()).hexdigest()==h
    schedules={b:archive.policy(b)[:3] for b in WIDTHS}
    manifest=dict(schedules=schedules,cores=cores,python=platform.python_version(),
                  flint=flint.__version__,compiler=subprocess.check_output(['g++','--version'],text=True).splitlines()[0],
                  flags=archive.OLD.FLAGS)
    (output/'run.json').write_text(json.dumps(manifest,sort_keys=True)+'\n')
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        libs=compile_variants(folder,directory)
        jobs=[[] for c in cores]
        for bits in WIDTHS:
            for source,b,j,pairs in groups(bits):
                jobs[j%len(cores)].append((source,b,j,pairs))
        children=[]
        for core,queue in zip(cores,jobs,strict=True):
            Random(f'{SEED} worker {core}').shuffle(queue)
            p=get_context('fork').Process(target=worker,args=(core,queue,libs,folder))
            p.start()
            children.append(p)
        print('started',len(children),'workers',sum(map(len,jobs)),'blocks',flush=True)
        for p in children:
            p.join()
        assert all(p.exitcode==0 for p in children)
        for name,header in [('blocks',HEADER),('timing',TIMES)]:
            rows=[]
            for core in cores:
                with (folder/f'{name}-{core}').open() as f:
                    r=csv.reader(f)
                    assert next(r)==header
                    rows.extend(r)
            rows.sort(key=lambda r:(SOURCES.index(r[0]),int(r[1]),int(r[2])))
            write(output/f'{name}.csv',header,rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('archive',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--cores',type=int,nargs='+',default=list(range(3,11)))
    args=parser.parse_args()
    run(args.archive.resolve(),args.output.resolve(),args.cores)
