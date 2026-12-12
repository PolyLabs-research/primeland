"""Test the central gap for the first product N=1 on the saved square panel."""
import csv
import gzip
from collections import Counter
from math import gcd
from pathlib import Path
from ranks import factors

HERE = Path(__file__).resolve().parent


def roots(h, parts):
    points = [0]
    for _, m in parts:
        t = (h//m)*pow(h//m, -1, m)
        points = [(x+d) % h for x in points for d in (t,-t)]
    return sorted(points)


def square(x, p, m):
    x %= m
    if not x:
        return True
    even = True
    while x % p == 0:
        x //= p
        even = not even
    return even and pow(x, (p-1)//2, p) == 1


def try_gap(h, limit):
    parts = list(factors(h))
    if all(p % 4 == 1 for p, _ in parts):
        return 'odd', 0, 0, 0
    if len(parts) == 1:
        return 'adjacent', 0, 0, 0
    points = roots(h, parts)
    left = points[len(points)//2-1]
    for a in range(2, limit+1):
        if gcd(a,h) != 1:
            continue
        z = (a+pow(a,-1,h))*((h+1)//2) % h
        if left < z < h-left:
            return 'gap', left, a, z
    for z in range(h//2, max(left,h//2-limit), -1):
        if all(square(z*z-1,p,m) for p,m in parts):
            return 'centre', left, 0, z
    return 'undecided', left, 0, 0


def main():
    assert __debug__
    counts = Counter()
    with gzip.open(HERE.parent/'closure'/'witnesses.txt.gz','rt') as f, (HERE/'middle.csv').open('w') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow('H verdict left_root a midpoint first_marker_repeat'.split())
        for line in f:
            h,q,retry,_,_ = map(int,line.split())
            if q != 1:
                continue
            verdict, left, a, z = try_gap(h,32)
            assert not retry or verdict == 'undecided'
            counts[verdict] += 1
            if a == 2:
                counts['via_two'] += 1
            writer.writerow([h,verdict,left,a,z,retry])
    print('Middle gap',counts)


if __name__ == '__main__':
    main()
