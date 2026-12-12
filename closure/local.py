"""Convert the previous rational local bounds to outward-rounded integers."""
from fractions import Fraction as F
from math import ceil, factorial, isqrt
from pathlib import Path
import csv

root = Path(__file__).resolve().parent
scale = 10**8
assert sum(F('0.694')**i/factorial(i) for i in range(8)) > 2
assert F('2.122')**2 > F(9,2) and F('3.14160')**2/6 < F('1.645')
assert F('2.122')*28 < 60 and 4*F('23.1')*28*F('1.645') < 66**2
with (root.parent/'tightening_local.csv').open() as src, (root/'coefficients.txt').open('w') as out:
    for row in csv.DictReader(src):
        key = row['label']
        m = int(key[1:])
        if key == 'N3':
            continue
        x = F(row['x'])
        # b = 1/(d sqrt(local length times local marker count)) <= x / m^(1/4).
        a = (x*scale)**4/m
        b = isqrt(isqrt(int(a))) + 1
        assert b**4 >= a
        if key=='S3':
            b = scale  # d=1/2 exactly
        rho = ceil(F(row['rho'])*scale)
        single = int(F(row['single'])*scale)
        if row['v']!='1':
            assert max(scale-rho,single)*2 >= scale and 3*rho<=2*scale+1000
        print(m if key[0]=='S' else -m, b, rho, single, file=out)
