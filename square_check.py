"""Finite part of the square-remainder theorem. Standard library, exact inequalities."""
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from pathlib import Path
import csv
import json

ROOT = Path(__file__).resolve().parent
LIMIT = 10_000
SMALL = (3, 5, 7, 9, 11, 13, 17, 19, 25, 81)


def cos_lower(x):
    t = (F(22, 7) * x)**2
    return 1 - t/2 + t**2/24 - t**3/720


def cos_upper(x):
    t = (F(314, 100) * x)**2
    return 1 - t/2 + t**2/24 - t**3/720 + t**4/40320


def powers():
    for p in range(3, LIMIT, 2):
        if any(p % i == 0 for i in range(3, int(p**0.5)+1, 2)):
            continue
        m = p
        while m < LIMIT:
            yield p, m
            m *= p


def support(m):
    squares = {i*i % m for i in range(m)}
    return [i for i in range(m) if (i*i-1) % m in squares]


def arc(m, points, h):
    # Shortest closed arc containing strictly more than half of the local points.
    a = h * pow(2, -1, m) % m
    t = sorted(a*x % m for x in points)
    k = len(t)//2
    gap = min(right-left for left, right in zip(t, t[k:] + [i+m for i in t[:k]]))
    assert 0 < 2*gap < m
    return gap, cos_upper(F(gap, m))/cos_lower(F(h, m))


def local_check(m):
    points = support(m)
    best = None
    for h in range(1, m//2+1):
        if gcd(h, m) > 1:
            continue
        gap, ratio = arc(m, points, h)
        best = min(best or (ratio, h, gap), (ratio, h, gap))
        if ratio < F(3, 10) and m not in SMALL:
            break
    ratio, h, gap = best
    assert m in SMALL or ratio < F(3, 10), m
    return ratio, (m, len(points), h, gap)


def verify_direct(m, n):
    # Count ordered pairs directly, then rule out a half-turn.
    mass = [0]*m
    for u in range(1, m):
        if gcd(u, m) == 1:
            mass[(u+n*pow(u, -1, m))*((m+1)//2) % m] += 1
    seq = [v for v in mass if v]
    assert any(x*x % m == n for x in range(1, m))
    assert len(seq) % 2 == 0 and seq[:len(seq)//2] != seq[len(seq)//2:]
    return len(seq)


def main():
    assert __debug__, 'Run without optimisation'
    small_primes = [p for p, m in powers() if p == m and p <= 53]
    lower = prod(cos_lower(F(1, p)) for p in small_primes)*(1-F(5, 106))
    assert lower > F(3, 10)
    rows = []
    ratios = {}
    for p, m in powers():
        ratios[m], row = local_check(m)
        rows.append(row)
    groups = {}
    for p, m in powers():
        if m in SMALL:
            groups.setdefault(p, [1]).append(m)
    direct = []
    combinations = 0
    for choices in product(*groups.values()):
        v = [m for m in choices if m != 1]
        if len(v) < 2:
            continue
        combinations += 1
        if any(ratios[m] < prod(cos_lower(F(1, t)) for t in v if t != m) for m in v):
            continue
        m = prod(v)
        n = 4 if m == 45 else 1
        direct.append([m, n, verify_direct(m, n)])
    with (ROOT/'square_arcs.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['prime_power', 'survivors', 'h', 'gap_numerator'])
        writer.writerows(sorted(rows))
    result = dict(prime_powers=len(rows), small_combinations=combinations,
                  direct_checks=sorted(direct))
    (ROOT/'square_check.json').write_text(json.dumps(result, indent=2)+'\n')
    print(result)


if __name__ == '__main__':
    main()
