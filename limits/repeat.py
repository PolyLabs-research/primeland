"""Compare both variance predictions on the remaining archived stretch grids."""
from moment import (HERE,Path,TemporaryDirectory,sys,csv,subprocess,read,FIELDS,
                    panel,params,compile_moments,execute,validate,stats,verify)
from targets import make_case


def cases():
    seen={params(case)[:3] for _,case,_ in panel(HERE)}
    for file in ('inputs','repeat'):
        for case in (HERE.parent/'stretches'/(file+'.txt')).read_text().splitlines():
            key=params(case)[:3]
            if key in seen:
                continue
            seen.add(key)
            assert make_case(*key).split()[4]==case.split()[4]
            yield file+'-'+case.split()[0],case


def measure(base):
    exe=compile_moments(base)
    with (base/'repeat.csv').open('x') as f:
        out=csv.DictWriter(f,fieldnames=FIELDS,lineterminator='\n')
        out.writeheader()
        for name,case in cases():
            r=execute(exe,case,name)
            validate(r,case)
            out.writerow(r)
            f.flush()


def check(base):
    rows=read(base/'repeat.csv')
    expected=list(cases())
    assert len(rows)==len(expected)==70
    errors=[]
    for row,(key,case) in zip(rows,expected):
        assert row['grid']==key
        validate(row,case)
        _,var,both,short=stats(row)
        errors.append((case.split()[1],abs(both/var-1),abs(short/var-1),key))
    for band in ['10','11','12','all']:
        r=[e for e in errors if band=='all' or band==e[0]]
        print(band,len(r),sum(b<a for _,a,b,_ in r),'wins for keeping the longer cycle')
        for k in [1,2]:
            worst=max(r,key=lambda e:e[k])
            print('mean and max absolute error (%)',float(100*sum(e[k] for e in r)/len(r)),
                  float(100*worst[k]),worst[3])


def integrity():
    verify()
    subprocess.run(['sha256sum','--quiet','-c','repeat.sha256'],cwd=HERE,check=True)


if __name__=='__main__':
    integrity()
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as tmp:
            measure(Path(tmp))
            check(Path(tmp))
    else:
        check(HERE)
