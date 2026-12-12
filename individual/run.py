"""Reproduce the individual period study with Python, C++17 and OpenMP."""
import csv
from collections import Counter
from math import isqrt
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from middle import try_gap

ROOT = Path(__file__).resolve().parent


def build(tmp, stem):
    binary = Path(tmp)/stem
    subprocess.run(['g++', '-O3', '-std=c++17', '-fopenmp', '-Wall', '-Wextra',
                    stem+'.cpp', '-o', binary], check=True)
    return subprocess.check_output([binary], text=True).splitlines()


def prime(p):
    return p > 1 and all(p%d for d in range(2, isqrt(p)+1))


def prime_study(tmp):
    roots = {}
    for line in build(tmp, 'convolution'):
        p, *row = map(int, line.split())
        roots[p] = row
    assert list(roots) == [p for p in range(11, 100001, 8) if prime(p)]
    with open('primes.csv','w') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['p','count','small_roots'])
        for p, row in roots.items():
            writer.writerow([p, len(row), ' '.join(map(str,row))])
    print('Eligible primes by number of short remainders', Counter(map(len,roots.values())))
    print('Short remainders', sum(map(len,roots.values())),
          'first empty', next(p for p,row in roots.items() if not row))

    # For every eligible prime compare the character calculation with the full
    # ordered-pair audit at all p and p^2 within that audit's scope.
    wanted, observed, sizes = set(), set(), {}
    for p in range(3,1001,2):
        if not prime(p):
            continue
        h = p
        while h <= 10000:
            sizes[h] = h-h//p
            for a in roots.get(p, ()):
                if h == p:
                    wanted.add((h,a*a % p,(p+1)//2,(p+1)//4))
                elif h == p*p:
                    b = p*((p+1)//4)-a
                    l = 2+p*((p-3)//2)
                    wanted.add((h,b*b % h,l,l//2))
            h *= p
    totals = [0,0,0]
    with open('power_check.csv','w') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(['h','constant','full','early'])
        for line in build(tmp, 'powers'):
            key,*entries = line.split()
            values = tuple(map(int,entries))
            if key == 'S':
                h,*counts = values
                assert sizes.pop(h) == sum(counts)
                totals = [a+b for a,b in zip(totals,counts)]
                writer.writerow(values)
            else:
                assert key == 'E'
                observed.add(values)
    assert not sizes and wanted == observed and len(wanted) == totals[2]
    print('Power check, constant/full/early', totals, flush=True)


def main():
    assert __debug__
    os.chdir(ROOT)
    os.environ.setdefault('OMP_NUM_THREADS','8')
    with TemporaryDirectory() as tmp:
        prime_study(tmp)
    for name in ('panels.py','middle.py','scale.py'):
        subprocess.run([sys.executable,'-B',name], check=True)
    with open('scale.csv') as f:
        for row in csv.DictReader(f):
            h = int(row['H'])
            tag,left,a,z = try_gap(h,32)
            assert tag == 'gap' and h-left == int(row['y'])
            print('H, pair member, intervening midpoint', h,a,z)


if __name__ == '__main__':
    main()
