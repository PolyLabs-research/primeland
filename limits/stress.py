"""Ten trillion starts. One observation per width for scale only."""
from sweep import (FIELDS,HERE,Path,Random,TemporaryDirectory,sys,subprocess,
                   csv,compile_engine,read,ceiling,one,validate,verify,audit)
from targets import new_case,params,totals,ten_hist


def requests(best):
    options=[3072,best,131072]
    Random(5048871).shuffle(options)
    assert len(set(options))==3
    return options


def measure(tmp,best):
    case=new_case('10T')
    exe=compile_engine(tmp,HERE/'engine.cpp')
    ref=None
    with (tmp/'stress.csv').open('x') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(FIELDS)
        for j,w in enumerate(requests(best)):
            labels=['100','16','0',str(j),str(w)]
            values,h=one(exe,case,16,w)
            totals(h,case)
            if ref is None:
                ref=h
                (tmp/'ten-bins.csv').write_text('count,frequency\n'+h.replace(' ',','))
            if h!=ref:
                raise ValueError('Disagreement between stress histograms')
            writer.writerow(labels+values)
            f.flush()


def check(base,best):
    rows=read(base/'stress.csv')
    case=new_case('10T')
    p,q,n,a,b=params(case)
    hist=ten_hist(base)
    second,odd=totals(hist,case)
    print('Stress',p,q,n,p*q,'maximum chunk',ceiling(p,16),'occupied',len(hist.splitlines()),
          'second moment sum',second,'odd bin',odd)
    assert len(rows)==3
    for j,(w,row) in enumerate(zip(requests(best),rows)):
        validate(row,['100','16','0',str(j),str(w)],case,hist)
        t=float(row['seconds'])
        print(w,row['widest'],row['chunks'],t,'s',int(row['peak_kib'])/1024,'MiB',p*q/t/1e9,'billion starts/s')


def integrity():
    verify()
    subprocess.run(['sha256sum','--quiet','-c','scale-plan.sha256','stress.sha256'],cwd=HERE,check=True)


if __name__=='__main__':
    integrity()
    best=audit(HERE,True)
    if sys.argv[1:]:
        assert sys.argv[1:]==['--full']
        with TemporaryDirectory() as path:
            measure(Path(path),best)
            check(Path(path),best)
    else:
        check(HERE,best)
