"""Audit receipts and exercise the exact histogram with short and uneven queues."""
from study import HERE, compile_engine, Path, TemporaryDirectory, sys, os, subprocess, study, read
from widths import audit
from paired import audit as audit_pairs
sys.path.insert(0,str(HERE.parent/'gaps'))
from small import sample


def small(sanitize):
    tests=list(sample())+[(521,65537,1,'SS'),(127,65537,1,'SS'),(8209,8329,1,'SS'),
                          (2053,4099,1,'SS'),(16411,16417,1,'SS')]
    assert len(tests)==69
    for p,q,n,_ in tests:
        for v in (p,q):
            assert all(v%i for i in range(2,int(v**0.5)+1))
    data=''.join(f'{i} 10 {p} {q} {kind} {n} 0 0\n' for i,(p,q,n,kind) in enumerate(tests))
    with TemporaryDirectory() as tmp:
        exe=compile_engine(Path(tmp),HERE/'check.cpp',sanitize)
        subprocess.run([exe],input=data,text=True,check=True,
                       env=dict(os.environ,OMP_DYNAMIC='FALSE',OMP_NUM_THREADS='5'))


def summarise():
    first,methods,final=study()
    for n in [8,16]:
        for m in methods:
            table=[row for row in final if row['threads']==n]
            print(n,m,'time',sum(r[m] for r in table),'maximum of median peaks',
                  max(r[m+'_mib'] for r in table))
        for m in methods[2:]:
            logs=[r for r in read(HERE/'test-log.csv') if r['threads']==str(n) and r['policy']==m]
            print(n,m,{k:sum(int(row[k]) for row in logs)
                       for k in ['phases','chunks','small','large','shortened']})
            if n==16:
                first_eight=sum(int(t['phases']) for t in logs if int(t['cpu'])<8)
                print('First eight workers',first_eight,'phases, share (%)',
                      100*first_eight/sum(int(t['phases']) for t in logs))
        print(n,'small-grid timings',
              {k:sum(r[k] for r in first if r['threads']==n)
               for k in first[0] if k not in ('threads','case') and not k.endswith('_mib')})
    audit(HERE)
    audit_pairs(HERE)


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--sanitize'])
    subprocess.run(['sha256sum','--quiet','-c','plan.sha256','methods.sha256',
                    'widths-plan.sha256','widths-methods.sha256','paired.sha256'],cwd=HERE,check=True)
    summarise()
    small('--sanitize' in sys.argv)
