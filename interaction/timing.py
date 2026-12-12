"""One worker, two costs, identical integer units, alternating run order."""
from design import HERE,read
import csv,subprocess,sys
from pathlib import Path
from tempfile import TemporaryDirectory
from statistics import median

FIELDS=['p','q','repeat','limited','cut','setup_us','sum_us']


def sequence():
    for rep in range(1,4):
        for i in (1,3,41,43):
            for v in (0,1):
                yield i,rep,(v+rep+i//2)%2


def verify(rows):
    raw=read(HERE/'new.csv')
    nums={}
    for (i,rep,v),row in zip(sequence(),rows,strict=True):
        p,q,t,limited,cut,a,b=map(int,row.values())
        assert [p,q,t,limited,cut]==[int(raw[i]['p']),int(raw[i]['q']),rep,v,
                                     int(raw[i]['cut']) if v else p-1]
        assert a>0 and b>0
        nums.setdefault((p,q,v),[]).append(a+b)
    for p,q,v in nums:
        if v:
            x,y=[median(nums[p,q,k])/1e6 for k in [0,1]]
            print(p,q,f'full {x:.5f}s, limited {y:.5f}s, {x/y:.2f}x')


def run():
    pairs=read(HERE/'new.csv')
    cmd=''.join(f"{pairs[i]['p']} {pairs[i]['q']} {r} {v}\n" for i,r,v in sequence())
    with TemporaryDirectory() as temp:
        exe=Path(temp)/'bench'
        subprocess.run(['g++','-std=c++17','-march=native','-O3','-fopenmp','-Wno-return-type',
                        HERE/'time.cpp','-o',exe],check=True)
        lines=subprocess.check_output([exe],input=cmd,text=True).splitlines()
    results=[]
    for (i,rep,v),line in zip(sequence(),lines,strict=True):
        values=list(map(int,line.split()))
        assert (values[7]<<40)+values[8]==int(pairs[i]['chosen' if v else 'whole'])
        results.append(dict(zip(FIELDS,values[:7],strict=True)))
    verify(results)
    return results


if __name__=='__main__':
    if len(sys.argv)>1:
        assert len(sys.argv)==3 and sys.argv[1]=='--save'
        rows=run()
        with open(sys.argv[2],'x') as out:
            w=csv.DictWriter(out,fieldnames=FIELDS,lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    else:
        verify(read(HERE/'timing.csv'))
