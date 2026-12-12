"""Check the finite mixed cases for every modulus supported on 3, 5, 7 and 11."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import prod, gcd
import csv
from square_check import F, ROOT, cos_lower, support
from certify import least

PRIMES = (3, 5, 7, 11)


def exceptional_powers(p, q):
    """Return the powers that need direct checks, plus omission of this prime."""
    powers = [1]
    other = prod(cos_lower(F(1, r)) for r in PRIMES if r not in (p, q))
    for e in range(1, 12):
        m = p**e
        points = sorted(x*pow(2, -1, m) % m for x in support(m))
        size = len(points)
        grids = (p-3)//2 + (p-1)*((e-1)//2) + 2
        c = other*cos_lower(F(1, m))

        def sufficient(d):
            return (F(22, 7)*d*(q-1))**2 < c*c*(q+1)

        if size >= 4 and grids >= 3 and sufficient(F(grids, size)):
            print(f'q={q}, p={p}, grid bound from {m}, direct choices {powers}')
            return powers
        offsets = [size*x-m*i for i, x in enumerate(points)]
        discrepancy = F(max(offsets)-min(offsets)+m, m*size)
        if not sufficient(discrepancy):
            powers.append(m)
    raise ArithmeticError('Grid bound not reached')


@lru_cache(maxsize=None)
def local_points(m, n):
    counts = Counter(d*d % m for d in range(m))
    return [(x, counts[(x*x-n) % m]) for x in range(m) if counts[(x*x-n) % m]]


def witness(squares, q):
    # N is 1 at every square component and a nonsquare at q, then scaled by a unit square.
    m = prod(squares)*q
    u = next(j for j in range(2, q) if pow(j, (q-1)//2, q) == q-1)
    n = (1+(u-1)*(m//q)*pow(m//q, -1, q)) % m
    for a in range(1, m):
        if gcd(a, m) > 1:
            continue
        residue = n*a*a % m
        points = [(0, 1)]
        for t in (*squares, q):
            unit = (m//t)*pow(m//t, -1, t)
            part = [(x*unit % m, w) for x, w in local_points(t, residue % t)]
            points = [((x+y) % m, w*v) for x, w in points for y, v in part]
        points.sort()
        seq = [w for x, w in points]
        if least(seq) == len(seq):
            return m, q, residue, len(seq)
    raise ArithmeticError((m, q))


def main():
    assert __debug__, 'Run without optimisation'
    rows = []
    for q in PRIMES[1:]:
        choices = [exceptional_powers(p, q) for p in PRIMES if p != q]
        for v in product(*choices):
            squares = [m for m in v if m != 1]
            if any(m not in (3, 9) for m in squares):
                rows.append(witness(squares, q))
    with (ROOT/'mixed_examples.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['modulus', 'nonsquare_prime', 'residue', 'period'])
        writer.writerows(sorted(rows))
    print(len(rows), 'full-length mixed witnesses')


if __name__ == '__main__':
    main()
