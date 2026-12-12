"""Rebuild masks directly at representative full-size inputs and on tiny grids."""
import sys
from tempfile import TemporaryDirectory
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from design import HERE,read,pairs,choices,prime,FIELDS
from collect import build,compute,COLUMNS,integrity
import moment
from targets import make_case
from collections import Counter


def earlier():
    # Vary the ratio and the prime residue block with square class.
    data=read(HERE/'fit.csv')+read(HERE/'reserve.csv')
    refs=[]
    for band in range(9,15):
        for j,sign in enumerate(SIGNS):
            candidates=[r for r in data if int(r['band'])==band and
                        r['class']==sign and int(r['block'])==(0,6,9,15)[j] and
                        int(r['ratio'])==(118,160,230,541)[(j+band)%4]]
            refs.append(candidates[-1])
    with TemporaryDirectory() as tmp:
        exe=moment.compile_moments(Path(tmp))
        def compare(r):
            case=make_case(int(r['p']),int(r['q']),int(r['N']))
            row=moment.execute(exe,case,r['band'])
            moment.validate(row,case)
            assert all(row[k]==r[k] for k in COLUMNS)
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(compare,refs))
    print(len(refs),'direct mask rebuilds agreed with dilations',flush=True)


def tiny(sanitize):
    n=0
    with TemporaryDirectory() as tmp:
        exe=build(Path(tmp),sanitize)
        for e,(p,q) in enumerate([(3,5),(5,7),(7,17),(13,19),(17,37),(29,31),
                                  (31,37),(41,211),(73,127),(101,103)]):
            pair=(e,0,0,p,q)
            assert prime(p) and prime(q)
            rows=[dict(zip(FIELDS,map(str,row))) for row in choices(pair)]
            out=compute(exe,(pair,rows))
            for verdict,r in zip(out,rows):
                N=int(r['N'])
                def local(z):
                    squares={x*x%z for x in range(z)}
                    return [int((x*x-N)%z in squares) for x in range(z)]
                a,b=local(p),local(q)
                X=sum(a[i]*b[i] for i in range(p))
                S=0
                for i in range(p*q):
                    S+=X*X
                    X+=a[i%p]*(b[(i+p)%q]-b[i%q])
                T=sum(sum(b[(y+i)%q] for i in range(p))**2 for y in range(q))
                assert list(map(int,verdict[-4:]))==[sum(a),sum(b),S,T]
                n+=1
    print(n,'direct window checks passed')


def design_check():
    rows=[list(r.values()) for r in read(HERE/'inputs.csv')]
    assert rows==[list(map(str,row)) for pair in pairs() for row in choices(pair)]
    assert rows==[[r[k] for k in FIELDS] for file in ['fit.csv','reserve.csv']
                  for r in read(HERE/file)]
    ids=Counter((r[3],r[4],r[7]) for r in rows)
    print(len(rows),'inputs,',len(ids),'distinct triples')


if __name__=='__main__':
    assert all(x in ['--sanitize','--large'] for x in sys.argv[1:])
    integrity()
    design_check()
    tiny('--sanitize' in sys.argv)
    if '--large' in sys.argv:
        earlier()
