"""Check the saved data, queue, independent moments and small histograms."""
from fractions import Fraction
from sweep import (HERE,Path,TemporaryDirectory,os,sys,subprocess,compile_engine,audit)
import moment
import stress
import repeat
from targets import make_case
sys.path.insert(0,str(HERE.parent/'gaps'))
from small import sample


def check_remainder(row,a,b):
    # Verify the centred product identity by rotating Python integer masks.
    p,q=len(a),len(b)
    def deviations(mask):
        r=len(mask)
        live=sum(mask)
        bits=sum(x<<i for i,x in enumerate(mask))
        for d in range(1,p):
            rotated=(bits<<d)|(bits>>(r-d))
            yield (r-1)*(rotated&bits).bit_count()-live*(live-1)
    numerator=sum(2*(p-d)*x*y for d,(x,y) in enumerate(zip(deviations(a),deviations(b)),1))
    _,variance,_,short=moment.stats(row)
    assert variance-short==Fraction(numerator,p*q*(p-1)*(q-1))


def direct(sanitize):
    tests=list(sample())
    extra=[(521,65537,1),(2053,4099,1),(8209,8329,1),(16411,16417,1)]
    cases=[make_case(p,q,n,i) for i,(p,q,n) in enumerate([r[:3] for r in tests]+extra)]
    assert len(cases)==68
    with TemporaryDirectory() as path:
        tmp=Path(path)
        exe=compile_engine(tmp,HERE/'check.cpp',sanitize)
        subprocess.run([exe],input='\n'.join(cases)+'\n',text=True,check=True,
            env=dict(os.environ,OMP_NUM_THREADS='5',OMP_DYNAMIC='FALSE'))
        exe=moment.compile_moments(tmp,sanitize)
        text=''.join(f'{p} {q} {n}\n' for p,q,n,_ in tests)
        out=subprocess.check_output([exe,'--direct'],input=text,text=True).splitlines()
        assert len(out)==len(tests)==64
        for (p,q,n,_),result in zip(tests,out):
            row=dict(zip(moment.METRICS,result.split()))
            row.update(p=p,q=q,N=n)
            def mask(r):
                squares={i*i%r for i in range(r)}
                return [int((i*i-n)%r in squares) for i in range(r)]
            a,b=mask(p),mask(q)
            # Independent sliding counts through the whole product cycle.
            counts={}
            x=sum(a[i]*b[i] for i in range(p))
            for i in range(p*q):
                counts[x]=counts.get(x,0)+1
                x+=a[i%p]*(b[(i+p)%q]-b[i%q])
            hist=''.join(f'{k} {v}\n' for k,v in sorted(counts.items()))
            moment.validate(row,make_case(p,q,n),hist)
            check_remainder(row,a,b)
            assert sum(sum(b[(i+j)%q] for j in range(p))**2 for i in range(q))==int(row['long_square'])
        print('64 direct moment checks with all cyclic lags, all four square classes and the odd bin passed')


def recorded():
    stress.integrity()
    moment.verify()
    audit(HERE,False)
    best=audit(HERE,True)
    stress.check(HERE,best)
    moment.check(HERE)
    repeat.integrity()
    repeat.check(HERE)


if __name__=='__main__':
    assert sys.argv[1:] in ([],['--sanitize'])
    recorded()
    direct('--sanitize' in sys.argv)
