"""Paired comparisons. Each block is resampled with all its timings together."""
from experiment import MODES,WIDTHS,BATCH,HERE,integrity
from follow import NAMES
import numpy as np
import csv,io,sys,os

REPS=40000
BLOCKS=128


def read(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))


def times(name,bits,names):
    n=len(names)
    a=np.zeros((2,BLOCKS,n,n,2),dtype=np.int64)
    order=np.zeros((2,BLOCKS,n,n),dtype=int)
    for row in read(name):
        if int(row['bits'])!=bits:
            continue
        t,b,j,k='AB'.index(row['cohort']),int(row['block']),int(row['pass']),names.index(row['mode'])
        assert not a[t,b,j,k].any()
        slot=np.count_nonzero(a[t,b,j,:,0])
        order[t,b,k,slot]+=1
        a[t,b,j,k]=int(row['scanner_ns']),int(row['complete_ns'])
    assert (a>0).all() and (a[:,:,:,:,1]>=a[:,:,:,:,0]).all() and (order==1).all()
    return a.mean(axis=2)/BATCH


def counts(bits):
    rows=[r for r in read('counts.csv') if int(r['bits'])==bits]
    assert [(r['cohort'],int(r['block'])) for r in rows]==[(t,b) for t in 'AB' for b in range(BLOCKS)]
    return {k:np.array([int(row[k]) for row in rows]).reshape(2,BLOCKS) for k in list(rows[0])[3:]}


def simulate(a,seed):
    rng=np.random.default_rng(seed)
    # Generate paired block frequencies in chunks, avoiding a large data cube.
    sums=np.empty((REPS,*a.shape[2:]))
    for i in range(0,REPS,500):
        indices=rng.integers(BLOCKS,size=(500,2,BLOCKS),dtype=np.int64)
        indices+=np.arange(1000).reshape(500,2,1)*BLOCKS
        freq=np.bincount(indices.ravel(),minlength=1000*BLOCKS).reshape(500,-1)
        sums[i:i+500]=(freq@a.reshape(2*BLOCKS,-1)).reshape(500,*a.shape[2:])
    return sums


def report():
    integrity()
    out=[['run','bits','mode','reference','measure','value','reference_value','saved_pct',
          'lower','upper','cohort_A','cohort_B','family_size']]
    for follow in [False,True]:
        names=NAMES if follow else MODES
        label='follow' if follow else 'main'
        for bits in WIDTHS:
            a=times('follow.csv' if follow else 'timings.csv',bits,names)
            metrics=['scanner_ns','complete_ns']
            if not follow:
                c=counts(bits)
                print(bits,'totals',{k:int(z.sum()) for k,z in c.items()})
                z=np.stack([c[k] for k in MODES],axis=-1)
                a=np.concatenate([a,z[:,:,:,None]/BATCH],axis=3)
                metrics+=['tests']
            draws=simulate(a,12122026+bits+100*follow)
            compares=[(k,0) for k in range(1,len(names))]+([(5,4),(6,4),(6,5)] if follow else [(2,1)])
            for i,j in compares:
                for t,metric in enumerate(metrics):
                    if follow and t==1 and (i,j) not in [(4,0),(5,4),(6,4),(6,5)]:
                        continue
                    r=1
                    if metric=='complete_ns':
                        r=8 if follow else 12
                    def gain(x,y):
                        return 100*(1-x/y)
                    val,ref=a[:,:,i,t],a[:,:,j,t]
                    v,w=val.mean(),ref.mean()
                    savings=gain(v,w)
                    qs=gain(draws[:,i,t],draws[:,j,t])
                    low,high=np.quantile(qs,[.025/r,1-.025/r])
                    cohorts=gain(val.mean(axis=1),ref.mean(axis=1))
                    out.append([label,bits,names[i],names[j],metric,
                                *[f'{x:.6f}' for x in (v,w,savings,low,high,*cohorts)],r])
                    if metric!='tests':
                        print(bits,names[i],names[j],metric,'%.3f %.3f / %.3f [%.3f, %.3f]'%(v,w,savings,low,high))
    return out


if __name__=='__main__':
    stream=io.StringIO()
    csv.writer(stream,lineterminator='\n').writerows(report())
    path=HERE/'scores.csv'
    if '--check' in sys.argv:
        assert stream.getvalue()==path.read_text()
    else:
        path.write_text(stream.getvalue())
