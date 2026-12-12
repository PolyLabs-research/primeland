"""Independent checks across wrapping, sign classes, and word boundaries."""
from math import gcd
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import argparse

ROOT = Path(__file__).resolve().parent


def sample():
    for p,q in [(3,5),(7,11),(19,41),(31,61),(31,67),(61,67),(67,131),
                (67,137),(127,131),(127,251),(131,263),(257,269),(521,523),
                (509,1031),(1019,2029),(1019,2053)]:
        kinds=set()
        for n in range(1,p*q):
            if gcd(n,p*q)!=1:
                continue
            kind=''.join('S' if pow(n,(r-1)//2,r)==1 else 'N' for r in (p,q))
            if kind not in kinds:
                yield (p,q,n,kind)
                kinds.add(kind)
            if len(kinds)==4:
                break


def check(sanitize=False):
    sample_cases=list(sample())
    assert len(sample_cases)==64
    with TemporaryDirectory() as tmp:
        opts=['-std=c++17','-O2','-march=native','-fopenmp','-Wno-return-type']
        if sanitize:
            opts+=['-O1','-fsanitize=address,undefined','-fno-sanitize-recover=all',
                   '-fno-omit-frame-pointer','-no-pie']
        for file in ('patterns','bench'):
            exe=Path(tmp)/file
            subprocess.run(['g++',*opts,ROOT/(file+'.cpp'),'-o',exe],check=True)
            cases=[r for r in sample_cases if file=='bench' or r[0]<200]
            data=''.join(f'{i} 10 {p} {q} {kind} {n} 0 0\n'
                         for i,(p,q,n,kind) in enumerate(cases))
            args=['check'] if file=='patterns' else [str(Path(tmp)/'bins.csv'),'short']
            out=subprocess.check_output([exe,*args],input=data,text=True,
                                        env=dict(os.environ,OMP_NUM_THREADS='3'))
            if file=='patterns':
                assert out==f'{len(cases)} complete word tables checked\n'
            else:
                assert len(out.splitlines())==1+3*len(cases)
            print(file,len(cases),'cases passed', '(sanitised)' if sanitize else '')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--sanitize',action='store_true')
    check(parser.parse_args().sanitize)
