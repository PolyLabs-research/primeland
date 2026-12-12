"""Measure product routing on synthetic inputs only, using the original archive."""
import argparse
import csv
import gc
import os
import subprocess
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory
from time import thread_time_ns as now
from forecast import *
import native

MAIN = ['bits','tag','block','core','products','labels','choices','divisors',
        'opened','hits','kept','expected','expected_kept','scan_ns','chosen_ns',
        'kept_direct_ns','kept_check_ns','lost_direct_ns','lost_check_ns']
LIVE = ['bits','block','products','labels','choices','divisors','opened','hits','kept',
        'pass','slot','route','scan_ns','total_ns']
ROUTES = ('direct','all','chosen')


def save(file,header,rows):
    with file.open('x') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def chosen(engine,ns,b,flags):
    # Only the product, width and frozen advice enter this timed path.
    shift=b-14
    idx=[i for i,n in enumerate(ns) if flags[(n>>shift)-COUNT]]
    if len(idx)==len(ns):
        return engine.scan(ns,b,0),idx
    output=[0]*len(ns)
    if idx:
        raw=engine.scan([ns[i] for i in idx],b,0)
        for i,d in zip(idx,raw,strict=True):
            output[i]=d
    return output,idx


def compare(engine,ns,b,flags,order):
    def one():
        begin=now()
        ds=engine.scan(ns,b,0)
        return ds,now()-begin
    def two():
        begin=now()
        route,idx=chosen(engine,ns,b,flags)
        return route,idx,now()-begin
    if order:
        raw,a=one()
        selected,idx,c=two()
    else:
        selected,idx,c=two()
        raw,a=one()
    return raw,a,selected,idx,c


def price(ns,raw,positions,truth,reverse):
    # Time direct factorisation and divisor checking on each actual hit.
    # The same direct call is required under all three choices on a joint miss.
    if not positions:
        return 0,0
    cases=[(ns[i],raw[i]) for i in positions]
    expected=[truth[i] for i in positions]
    def direct():
        t=now()
        ans=[native.old.OLD.from_flint(n) for n,d in cases]
        elapsed=now()-t
        assert ans==expected
        return elapsed
    def check():
        t=now()
        ans=[native.old.OLD.factor_cofactors(n,d) for n,d in cases]
        elapsed=now()-t
        assert ans==expected
        return elapsed
    if reverse:
        v=check()
        return direct(),v
    return direct(),check()


def record(engine,core,b,tag,j,tables):
    pairs=sample(b,tag,j)
    ns=[p*q for p,q in pairs]
    truth=[((p,1),(q,1)) for p,q in pairs]
    flags,probs=tables[b]
    rng=Random(f'{SEED} order {b} {tag} {j}')
    raw,a,selected,idx,c=compare(engine,ns,b,flags,rng.randrange(2))
    labels=[advice_index(n,b) for n in ns]
    assert idx==[i for i,x in enumerate(labels) if flags[x]]
    assert selected==[d if flags[x] else 0 for d,x in zip(raw,labels,strict=True)]
    assert all(not d or d in pair for pair,d in zip(pairs,raw,strict=True))
    kept=[i for i,d in enumerate(selected) if d]
    lost=[i for i,d in enumerate(raw) if d and not selected[i]]
    good=price(ns,raw,kept,truth,rng.randrange(2))
    bad=price(ns,raw,lost,truth,rng.randrange(2))
    return [b,tag,j,core,fingerprint(ns),fingerprint(pairs),fingerprint(idx),fingerprint(raw),
            len(idx),len(kept)+len(lost),len(kept),fsum(probs[x] for x in labels),
            fsum(probs[labels[i]] for i in idx),a,c,*good,*bad]


def worker(core,number,workers,so,directory,tables):
    os.sched_setaffinity(0,{core})
    engine=native.old.Engine(so)
    gc.disable()
    jobs=[(b,tag,j) for b in WIDTHS for tag in ('A','B') for j in range(number,NTEST,workers)]
    Random(f'{SEED} worker {number}').shuffle(jobs)
    for b in WIDTHS:
        warm=[p*q for p,q in sample(b,'cal',0,32)]
        engine.scan(warm,b,0)
        chosen(engine,warm,b,tables[b][0])
        engine.complete(warm[:1],b,2)
    rows=[record(engine,core,b,tag,j,tables) for b,tag,j in jobs]
    save(directory/str(core),MAIN,rows)
    print(core,len(rows),'blocks finished',flush=True)


def full(engine,ns,b,flags,k):
    if k==0:
        t=now()
        ans=[native.old.OLD.from_flint(n) for n in ns]
        return ans,None,None,0,now()-t
    t=now()
    if k==1:
        raw=engine.scan(ns,b,0)
        idx=None
    else:
        raw,idx=chosen(engine,ns,b,flags)
    mid=now()
    ans=[native.old.OLD.factor_cofactors(n,d) if d else native.old.OLD.from_flint(n)
         for n,d in zip(ns,raw,strict=True)]
    return ans,raw,idx,mid-t,now()-t


def live(so,core,j,b,flags,directory):
    os.sched_setaffinity(0,{core})
    engine=native.old.Engine(so)
    gc.disable()
    pairs=sample(b,'live',j)
    ns=[p*q for p,q in pairs]
    idx=[i for i,n in enumerate(ns) if flags[advice_index(n,b)]]
    # Warm both paths and obtain the reference record outside the clock.
    ref=engine.scan(ns,b,0)
    keep=[d if flags[advice_index(n,b)] else 0 for n,d in zip(ns,ref,strict=True)]
    for k in range(3):
        full(engine,ns[:4],b,flags,k)
    common=[b,j,fingerprint(ns),fingerprint(pairs),fingerprint(idx),fingerprint(ref),
            len(idx),sum(map(bool,ref)),sum(map(bool,keep))]
    rng=Random(f'{SEED} complete {j}')
    order=[0,1,2]
    rng.shuffle(order)
    indices=list(range(BLOCK))
    rows=[]
    for rep in range(3):
        rng.shuffle(indices)
        batch=[ns[i] for i in indices]
        truth=[((pairs[i][0],1),(pairs[i][1],1)) for i in indices]
        for slot,k in enumerate(order[rep:]+order[:rep]):
            ans,raw,used,t,z=full(engine,batch,b,flags,k)
            assert ans==truth
            if k:
                assert raw==[(ref if k==1 else keep)[i] for i in indices]
            if k==2:
                assert used==[i for i,n in enumerate(batch) if flags[advice_index(n,b)]]
            rows.append(common+[rep,slot,ROUTES[k],t,z])
            del ans,raw,used
    save(directory/f'live{j}',LIVE,rows)
    print('full block',j,'finished',flush=True)


def launch(target,params):
    children=[]
    for args in params:
        proc=get_context('fork').Process(target=target,args=args)
        proc.start()
        children.append(proc)
    for proc in children:
        proc.join()
    assert all(p.exitcode==0 for p in children)


def merge(files,path,header):
    rows=[]
    for file in files:
        with file.open() as f:
            r=csv.reader(f)
            assert next(r)==header
            rows.extend(r)
    if header==MAIN:
        rows.sort(key=lambda row:(int(row[0]),row[1],int(row[2])))
    save(path,header,rows)


def run(archive,out,cores):
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','design.sha256','locked.sha256'],cwd=HERE,check=True)
    config,tables=read_tables()
    assert len(cores)==8 and set(cores)<=os.sched_getaffinity(0)
    assert len({Path(f'/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list').read_text()
                for c in cores})==8
    out.mkdir(parents=True,exist_ok=True)
    assert not any(out.iterdir())
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        so=native.load(archive,folder)
        for b in WIDTHS:
            assert json.loads(json.dumps(native.old.policy(b)[:3]))==config['prices'][str(b)]['schedule']
        launch(worker,[(core,i,len(cores),so,folder,tables) for i,core in enumerate(cores)])
        merge([folder/str(core) for core in cores],out/'increment.csv',MAIN)
        b=config['focus']
        launch(live,[(so,core,i,b,tables[b][0],folder) for i,core in enumerate(cores)])
        merge([folder/f'live{j}' for j in range(8)],out/'live.csv',LIVE)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('archive',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--cores',type=int,nargs=8,default=list(range(3,11)))
    args=parser.parse_args()
    run(args.archive,args.output,args.cores)
