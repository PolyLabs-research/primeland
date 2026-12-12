"""Time paired blocks on one worker. Resolve all misses with the same FLINT."""
from experiment import *
from flint import fmpz
import flint
import gc
import csv
import platform
from tempfile import TemporaryDirectory

REPEATS=6
FIELDS=['bits','cohort','block','pass','mode','scanner_ns','complete_ns']
COUNT_FIELDS=['bits','cohort','block','hits','visits','common','oracle',
              *MODES,*['changed_'+m for m in MODES[2:5]]]


def complete(nums,out):
    answers=[]
    for n,d in zip(nums.tolist(),out[:,0].tolist(),strict=True):
        if d:
            e,r=divmod(n,d)
            assert r==0 and d<e and fmpz(d).is_prime() and fmpz(e).is_prime()
        else:
            pairs=fmpz(n).factor()
            assert len(pairs)==2
            (x,j),(y,k)=pairs
            d,e=int(x),int(y)
            if d>e: d,e=e,d
            assert j==k==1 and d*e==n
        answers.append(d)
    return answers


def reference(obs,rules):
    counts=[]
    for mode in range(len(MODES)):
        ix=rules[mode,obs[:,0]]
        checks=obs[np.arange(len(obs)),5+ix] if mode!=5 else obs[:,4]
        choice=ix if mode!=5 else np.full(len(obs),28)
        counts.append(np.column_stack((obs[:,2],obs[:,1],checks,choice)).astype(np.uint32))
    return np.stack(counts)


def validate(nums,truth,obs):
    for n,d,hit,t in zip(nums.tolist(),truth.tolist(),obs[:,2].tolist(),obs[:,1].tolist()):
        # Check the true stop from the input's hidden midpoint.
        v=isqrt(n)+1
        v+=int((v&1)!=(n%4==1))
        j=((d+n//d)//2-v)//2
        assert 0<=j and (d+n//d)//2==v+2*j
        assert hit==(d if j<DEPTH else 0) and t==min(j+1,DEPTH)


def observe(engine,bits,tag):
    nums,truth=products(bits,tag)
    obs=engine.audit(nums)
    rules=frozen(bits)
    validate(nums,truth,obs)
    refs=reference(obs,rules)
    counts=[]
    for j in range(0,len(nums),BATCH):
        v=obs[j:j+BATCH]
        z=refs[:,j:j+BATCH]
        counts.append([bits,tag,j//BATCH,np.count_nonzero(v[:,2]),v[:,1].sum(),v[:,3].sum(),
                        v[:,5:].min(axis=1).sum(),*z[:,:,2].sum(axis=1),
                        *np.count_nonzero(z[2:5,:,3]!=z[1,:,3],axis=1)])
    meta=dict(products=fingerprint(nums),truth=fingerprint(truth),observations=fingerprint(obs))
    return nums,truth,refs,rules,counts,meta


def measure(engine,bits,tag,inputs):
    nums,truth,refs,rules=inputs[:4]
    rng=Random(f'{SEED} clock {bits} {tag}')
    rows=[]
    for block in range(len(nums)//BATCH):
        order=list(range(len(MODES)))
        rng.shuffle(order)
        idx=list(range(block*BATCH,(block+1)*BATCH))
        for rep in range(REPEATS):
            rng.shuffle(idx)
            x=nums[idx]
            true=truth[idx].tolist()
            for m in order[rep:]+order[:rep]:
                rule=rules[m]
                start=now()
                out=engine.run(x,m,rule)
                split=now()
                answers=complete(x,out)
                stop=now()
                assert answers==true and np.array_equal(out,refs[m,idx])
                rows.append([bits,tag,block,rep,MODES[m],split-start,stop-start])
                del out,answers
    return rows


def write(name,headers,rows):
    with (HERE/name).open('x') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(headers)
        w.writerows(rows)


def run():
    integrity()
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    meta=dict(flint=flint.__version__,numpy=np.__version__,python=platform.python_version(),
              cpu=list(os.sched_getaffinity(0)))
    timed=[]
    counts=[]
    with TemporaryDirectory() as folder:
        engine=Engine(compile_engine(folder))
        gc.disable()
        for bits in WIDTHS:
            warm,_=products(bits,'fit',BATCH)
            for mode,r in enumerate(frozen(bits)):
                complete(warm,engine.run(warm,mode,r))
            for tag in ('A','B'):
                inputs=observe(engine,bits,tag)
                meta[str(bits)+tag]=inputs[-1]
                counts.extend(inputs[4])
                timed.extend(measure(engine,bits,tag,inputs))
                print(bits,tag,'passed',len(inputs[0]),flush=True)
        gc.enable()
    save(HERE/'inputs.json',meta)
    write('timings.csv',FIELDS,timed)
    write('counts.csv',COUNT_FIELDS,counts)


if __name__=='__main__':
    run()
