"""Calibrate CPU prices and seal the deterministic product tables."""
from forecast import *
import native
import os
import subprocess
from tempfile import TemporaryDirectory
from time import thread_time_ns as now


def cost(b,engine):
    t=now()
    pairs=sample(b,'cal',0,4096)
    ns=[p*q for p,q in pairs]
    ends,ids,plans,_=native.old.policy(b)
    groups=[[] for _ in plans]
    for n in ns:
        groups[ids[bisect_left(ends,n)]].append(n)
    gen=now()-t
    engine.scan(ns[:32],b,0)
    begin=now()
    def price(xs):
        t=now()
        engine.scan(xs,b,0)
        return (now()-t)/len(xs)
    base=price(ns)
    costs=[price(xs) if len(xs)>=32 else base for xs in groups]
    direct,_,(total,_)=engine.complete(ns[:512],b,2)
    t=now()
    checked=[native.old.OLD.factor_cofactors(n,p) for n,(p,q) in zip(ns[:512],pairs[:512])]
    verify=now()-t
    assert checked==direct==[((p,1),(q,1)) for p,q in pairs[:512]]
    calibration=now()-begin
    cfg=dict(schedule=[ends,ids,plans],direct_ns=total/512,check_ns=verify/512,
             scan_ns=costs,counts=list(map(len,groups)),pooled_ns=base,
             calibration_ns=calibration,generation_ns=gen,products=fingerprint(ns))
    t=now()
    flags,prob,report=table(b,cfg)
    cfg.update(table_ns=now()-t,advice=flags.hex(),report=report)
    print(b,'direct %.1f µs, pooled %.2f µs, hits %.4f%%, open %.1f%%, predicted %.1f ns vs better fixed'%(
        total/512000,base/1000,report['hit']*100,report['opened']*100,report['edge_ns']),flush=True)
    return cfg


def run(directory,path):
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','design.sha256'],check=True,cwd=HERE)
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    with TemporaryDirectory() as temp:
        lib=native.load(directory,temp)
        engine=native.old.Engine(lib)
        prices={b:cost(b,engine) for b in WIDTHS}
    focus=max(WIDTHS,key=lambda b:prices[b]['report']['edge_ns'])
    print('Live check width',focus)
    with path.open('x') as f:
        json.dump(dict(prices=prices,focus=focus),f,sort_keys=True)
        f.write('\n')


if __name__=='__main__':
    run(sys.argv[1],Path(sys.argv[2]))
