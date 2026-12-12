"""Separate the cost of classifying, dispatching and advancing masks."""
from experiment import *
from collect import complete,reference,validate,write,FIELDS
import gc
from tempfile import TemporaryDirectory

NAMES=('fixed','constant','density','free','shift','shift_density','shift_ratio','last_two')
INDEX=[0,0,1,1,0,1,2,0]


def fresh(bits,tag):
    old,_=products(bits,tag)
    seen=set(old.tolist())
    values=pool(bits)
    cut=len(values)//4
    lo,hi={'A':(2*cut,3*cut),'B':(3*cut,len(values))}[tag]
    rng=Random(f'{SEED} word draw {bits} {tag}')
    rows={}
    while len(rows)<32768:
        a,b=values[rng.randrange(lo,hi)],values[rng.randrange(lo,hi)]
        n=a*b
        if a!=b and n.bit_length()==bits and n not in seen:
            rows[n]=min(a,b)
    return np.array(list(rows),dtype=np.uint64),np.array(list(rows.values()),dtype=np.uint32)


class Follow(Engine):
    def __init__(self,folder):
        path=Path(folder)/'word.so'
        subprocess.run(['g++','-std=c++17','-Wall','-Wextra','-O3','-march=native','-fPIC',
                        '-shared',HERE/'shift.cpp','-o',path],check=True)
        super().__init__(path)
        self.lib.more.argtypes=self.lib.scan.argtypes
        self.lib.more.restype=None
        self.lib.verify_word.restype=ct.c_bool
        assert self.lib.verify_word()

    def run(self,nums,mode,policy):
        assert nums.dtype==np.uint64 and nums.flags.c_contiguous
        assert policy.dtype==np.uint8 and policy.flags.c_contiguous and policy.size==256
        out=np.empty((len(nums),4),dtype=np.uint32)
        self.lib.more(nums.ctypes.data,len(nums),mode,policy.ctypes.data,out.ctypes.data)
        return out


def observe(engine,bits,tag):
    nums,truth=fresh(bits,tag)
    obs=engine.audit(nums)
    rules=frozen(bits)
    validate(nums,truth,obs)
    refs=reference(obs,rules)
    meta=dict(products=fingerprint(nums),truth=fingerprint(truth),observations=fingerprint(obs),
              hits=int(np.count_nonzero(obs[:,2])),tests=refs[:,:,2].sum(axis=1).tolist())
    return nums,truth,refs,rules,meta


def run():
    integrity()
    subprocess.run(['sha256sum','--quiet','-c','follow.sha256'],cwd=HERE,check=True)
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    rows=[]
    meta={}
    with TemporaryDirectory() as folder:
        engine=Follow(folder)
        gc.disable()
        for bits in WIDTHS:
            warm,_=products(bits,'fit',BATCH)
            for mode,j in enumerate(INDEX):
                complete(warm,engine.run(warm,mode,frozen(bits)[j]))
            for tag in ('A','B'):
                nums,truth,refs,rules,meta[str(bits)+tag]=observe(engine,bits,tag)
                rng=Random(f'{SEED} shift clock {bits} {tag}')
                for block in range(len(nums)//BATCH):
                    order=list(range(len(NAMES)))
                    rng.shuffle(order)
                    idx=list(range(block*BATCH,(block+1)*BATCH))
                    for rep in range(len(NAMES)):
                        rng.shuffle(idx)
                        x=nums[idx]
                        expected=truth[idx].tolist()
                        free=refs[1,idx,3].astype(np.uint8)
                        for m in order[rep:]+order[:rep]:
                            j=INDEX[m]
                            rule=free if m==3 else rules[j]
                            start=now()
                            out=engine.run(x,m,rule)
                            mid=now()
                            answer=complete(x,out)
                            end=now()
                            assert answer==expected and np.array_equal(out,refs[j,idx])
                            rows.append([bits,tag,block,rep,NAMES[m],mid-start,end-start])
                            del answer,out
                print(bits,tag,'passed',flush=True)
        gc.enable()
    save(HERE/'fresh.json',meta)
    write('follow.csv',FIELDS,rows)


if __name__=='__main__':
    run()
