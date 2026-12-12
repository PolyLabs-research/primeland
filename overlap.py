"""Finite reduction for overlapping nonsquare counts, through prime 13."""
from functools import lru_cache
from itertools import product, combinations
from collections import Counter
from math import prod, gcd
import csv
from square_check import F, ROOT, cos_lower, support
from mixed_check import local_points
from certify import least

PRIMES = (3, 5, 7, 11, 13)
SETS = tuple(ns for k in range(1, len(PRIMES)) for ns in combinations(PRIMES[1:], k))
PI_UP = F(22, 7)


@lru_cache(None)
def points(m):
    return tuple(x*pow(2, -1, m) % m for x in support(m))


@lru_cache(None)
def discrepancy(group):
    m = prod(group)
    vals = [0]
    for t in group:
        local = [x*(m//t) for x in points(t)]
        vals = [(x+y) % m for x in vals for y in local]
    size = len(vals)
    offsets = [size*x-i*m for i, x in enumerate(sorted(vals))]
    return F(max(offsets)-min(offsets)+m, m*size)


def lower_squared(squares, ns):
    return (prod(cos_lower(F(1, m))**2 for m in squares)
            * prod(F(q+1, (q-1)**2) for q in ns))


def first_permanent(p, ns):
    others = [r for r in PRIMES if r != p and r not in ns]
    for e in range(1, 12):
        m = p**e
        size = len(points(m))
        grids = (p-3)//2 + (p-1)*((e-1)//2) + 2
        if (size >= 4 and grids >= 3 and
                (PI_UP*grids/size)**2 < lower_squared(others+[m], ns)):
            return e
    raise ArithmeticError((p, ns))


def trials(ns, ps, limits):
    for exps in product(*(range(e) for e in limits)):
        sq = tuple(p**e for p, e in zip(ps, exps) if e)
        if not any(m not in (3, 9) for m in sq):
            continue
        c2 = lower_squared(sq, ns)
        groups = (g for k in range(1, min(3, len(sq))+1) for g in combinations(sq, k))
        group = next((g for g in groups if (PI_UP*discrepancy(g))**2 < c2), ())
        yield sq, group


def witness(sq, ns):
    # Combine the square classes and nonsquare classes, then vary the unit scale.
    m = prod(sq)*prod(ns)
    components = sq + ns
    units = {t: (m//t)*pow(m//t, -1, t) for t in components}
    base = sum(units[t] for t in sq)
    for q in ns:
        base += units[q]*next(x for x in range(2, q) if pow(x, (q-1)//2, q) == q-1)
    for a in range(1, m):
        if gcd(a, m) != 1:
            continue
        n = base*a*a % m
        vals = [(0, 1)]
        for t in components:
            part = [(x*units[t] % m, w) for x, w in local_points(t, n % t)]
            vals = [((x+y) % m, w*v) for x, w in vals for y, v in part]
        seq = [w for _, w in sorted(vals)]
        if least(seq) == len(seq):
            return n, len(seq)
    raise ArithmeticError((sq, ns))


def main():
    assert __debug__, 'Run without optimisation'
    rows = []
    limits_table = []
    counts = Counter()
    for ns in SETS:
        ps = [p for p in PRIMES if p not in ns]
        limits = [first_permanent(p, ns) for p in ps]
        limits_table.append([prod(ns)] + [0 if p in ns else p**limits[ps.index(p)]
                                         for p in PRIMES])
        for sq, group in trials(ns, ps, limits):
            m = prod(sq)*prod(ns)
            counts[len(group)] += 1
            if group:
                rows.append([m, prod(ns), prod(group), '', ''])
            else:
                n, length = witness(sq, ns)
                rows.append([m, prod(ns), '', n, length])
    for name, header, data in [
        ('overlap_limits.csv', ['nonsquare_product', *PRIMES], limits_table),
        ('overlap_cases.csv', ['effective_modulus', 'nonsquare_product', 'circle_group',
                               'residue', 'period'], rows),
    ]:
        with (ROOT/name).open('w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(header)
            writer.writerows(sorted(data))
    print(len(rows), 'finite cases by group size (zero means direct)', sorted(counts.items()))


if __name__ == '__main__':
    main()
