"""Complete follow-up on the previously selected width with a negative control."""
from measure import *

B=86
WORKERS=8
PER_CORE=16
HEADER=['core','index','products','labels','choices','divisors','opened','hits','kept',
        'keep_direct','keep_verify','drop_direct','drop_verify','order','direct0','direct1',
        'always','rule','always_scan','rule_scan']


def sequence(i,j):
    rng=Random(f'{SEED} repeat orders {i} {j//4}')
    order=[0,1,2,3]
    rng.shuffle(order)
    return order[j%4:]+order[:j%4]


def repeated(core,i,so,flags,folder):
    os.sched_setaffinity(0,{core})
    engine=native.old.Engine(so)
    gc.disable()
    rows=[]
    warm=[p*q for p,q in sample(B,'cal',0,32)]
    for m in (0,1,2):
        full(engine,warm,B,flags,m)
    for j in range(PER_CORE):
        ix=i*PER_CORE+j
        pairs=sample(B,'repeat',ix)
        ns=[p*q for p,q in pairs]
        truth=[((p,1),(q,1)) for p,q in pairs]
        order=sequence(i,j)
        totals=[0]*4
        scan=[0]*4
        outputs={}
        for route in order:
            mode=(0,0,1,2)[route]
            ans,raw,idx,t,z=full(engine,ns,B,flags,mode)
            assert ans==truth
            totals[route]=z
            scan[route]=t
            if mode:
                outputs[mode]=raw,idx
            del ans,raw,idx
        ref,_=outputs[1]
        chosen_raw,ids=outputs[2]
        assert ids==[x for x,n in enumerate(ns) if flags[advice_index(n,B)]]
        assert chosen_raw==[d if flags[advice_index(n,B)] else 0 for n,d in zip(ns,ref,strict=True)]
        kept=[x for x,d in enumerate(chosen_raw) if d]
        lost=[x for x,d in enumerate(ref) if d and not chosen_raw[x]]
        k=price(ns,ref,kept,truth,ix%2)
        l=price(ns,ref,lost,truth,(ix+1)%2)
        rows.append([core,ix,fingerprint(ns),fingerprint(pairs),fingerprint(ids),fingerprint(ref),
                     len(ids),len(kept)+len(lost),len(kept),*k,*l,''.join(map(str,order)),
                     *totals,*scan[2:]])
        if (j+1)%4==0:
            print(core,j+1,'blocks done',flush=True)
    save(folder/str(core),HEADER,rows)


def run_repeat(archive,out):
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','design.sha256','locked.sha256','repeat.sha256'],cwd=HERE,check=True)
    settings,tables=read_tables()
    assert settings['focus']==B and not out.exists()
    cores=list(range(3,11))
    with TemporaryDirectory() as tmp:
        folder=Path(tmp)
        so=native.load(archive,folder)
        assert json.loads(json.dumps(native.old.policy(B)[:3]))==settings['prices'][str(B)]['schedule']
        launch(repeated,[(core,i,so,tables[B][0],folder) for i,core in enumerate(cores)])
        merge([folder/str(core) for core in cores],out,HEADER)


if __name__=='__main__':
    run_repeat(sys.argv[1],Path(sys.argv[2]))
