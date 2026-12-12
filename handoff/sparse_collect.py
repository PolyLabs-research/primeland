"""Retiming the frozen solver with sparse replacements."""
from sparse import *
import collect
import gc
import sys
import os
import subprocess
from multiprocessing import get_context
from tempfile import TemporaryDirectory

META=['bits','block','core','input','truth','trace','miss_flags']
CLOCK=['bits','block','ordinary','pass','slot','route','scan_ns','total_ns']


def worker(core,ids,libs,folder):
    os.sched_setaffinity(0,{core})
    engines=[collect.archive.Engine(path) for path in libs]
    gc.disable()
    rows=[]
    times=[]
    for b,(n,size) in DESIGN.items():
        for j in ids:
            pairs,idx=make(b,j)
            ns=[p*q for p,q in pairs]
            ref=engines[0].scan(ns,b,0,True)
            assert engines[1].scan(ns,b,0,True)==ref
            assert all(t[0] and t[1]==t[2]==0 for t in ref[:n])
            assert all(not t[0] or t[0] in pair for t,pair in zip(ref,pairs,strict=True))
            rows.append([b,j,core,fingerprint([ns,idx]),fingerprint(pairs),fingerprint(ref),
                         ''.join(str(int(t[0]==0)) for t in ref[n:])])
            if j==ids[0]:
                for engine in engines:
                    engine.complete(ns[:size],b,0)
            rng,levels=order(b,j)
            for k in levels:
                indices=list(range(n))
                for a in range(k):
                    indices[idx[a]]=n+a
                lead=rng.randrange(2)
                for rep in range(2):
                    rng.shuffle(indices)
                    batches=[]
                    for x in range(0,n,size):
                        block=indices[x:x+size]
                        batches.append(([ns[i] for i in block],[ref[i][0] for i in block],
                                        [((pairs[i][0],1),(pairs[i][1],1)) for i in block]))
                    for slot in range(2):
                        mode=lead^rep^slot
                        engine=engines[mode]
                        total=scan=0
                        for batch,raw,truth in batches:
                            ans,actual,(elapsed,t)=engine.complete(batch,b,0)
                            assert ans==truth and actual==raw
                            total+=elapsed
                            scan+=t
                            del ans,actual
                        times.append([b,j,k,rep,slot,collect.ROUTES[mode],scan,total])
        print(core,b,'finished',flush=True)
    collect.write(folder/f'blocks-{core}',META,rows)
    collect.write(folder/f'times-{core}',CLOCK,times)


def run(directory,out):
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','before.sha256','sparse.sha256'],cwd=HERE,check=True)
    sys.path.insert(0,str(directory))
    import scale_config
    collect.archive=scale_config
    for f,h in json.loads((HERE.parent/'decision/legacy.json').read_text()).items():
        if not f.endswith('.gz'):
            assert collect.sha256((directory/f).read_bytes()).hexdigest()==h
    settings=json.loads((HERE/'run.json').read_text())
    for b in DESIGN:
        assert json.loads(json.dumps(scale_config.policy(b)[:3]))==settings['schedules'][str(b)]
    cores=settings['cores']
    assert set(cores)<=os.sched_getaffinity(0)
    out.mkdir(exist_ok=True,parents=True)
    assert not any(out.iterdir())
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        libs=collect.compile_variants(folder,directory)
        children=[]
        for i,core in enumerate(cores):
            ids=list(range(i,GROUPS,len(cores)))
            p=get_context('fork').Process(target=worker,args=(core,ids,libs,folder))
            p.start()
            children.append(p)
        for p in children:
            p.join()
        assert all(p.exitcode==0 for p in children)
        for name,header in [('blocks',META),('times',CLOCK)]:
            rows=[]
            for core in cores:
                with (folder/f'{name}-{core}').open() as f:
                    reader=csv.reader(f)
                    assert next(reader)==header
                    rows.extend(reader)
            rows.sort(key=lambda x:(int(x[0]),int(x[1])))
            collect.write(out/f'sparse-{name}.csv',header,rows)


if __name__=='__main__':
    run(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
